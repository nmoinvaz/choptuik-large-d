"""A second float64 writing of K(lam, e) of proof/A_all_modes_box.md, for its review.

It takes only Y and omega from the box's center (poly.json: Chebyshev series in e) and makes E, c, Z and the
linearized equations itself, order by order in u, from proof/A_all.md section 1.  Coefficients are f_j rho^j.

    python3 mode_box_review.py back  POLY                       residual of the Y equation at five e
    python3 mode_box_review.py node  POLY                       K h against mode_box.Node at three lam and two e
    python3 mode_box_review.py count POLY --e=1/4000 --a=-0.1 [--want=3] [--out=F.json]
    python3 mode_box_review.py norms POLY RECORDS.jsonl ... --J=30   |(1-K)^-1| on the block against the records' X
    python3 mode_box_review.py weights FIELDS.npz               a weighted residual between the nodes of y
    python3 mode_box_review.py cover POLY RECORDS.jsonl ... --re=-0.1 --fields=A.npz --cert=nk_box1.json
                               [--fields2=B.npz --poly2=P2.json --cert2=C2.json or join.log]
                               one line's records cover 0 <= Im lam <= omega; A about POLY, B about P2
    python3 mode_box_review.py moved POLY --code=mode_box.py [--e=1/2000 --R=1e-7 --N=14]
                               moved_by's bound against the largest change of a field I find with |dY| + |dw| = R

--J --M: the block's largest power (20; norms needs 30 to agree within 1%) and odd harmonic.  Exit 0 when the check holds.
--mutate= noE (no change of E), B (2j+1 for 2j in the Z equation), c (the background's c' = E c, not E c/2),
tight (weights: La taken as the Lebesgue
constant itself, without its margin), drop (cover: the records over the line's middle left out), far (cover: the second center's
omega moved by 1e-8), low (moved: the bound halved).
"""
import ast
import hashlib
import json
import os
import re
import sys
from fractions import Fraction

import numpy as np

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--") and "=" in v)
mutate = kw.get("mutate") if kw.get("mutate") in ("noE", "B", "c") else None
RHO = 41 / 1024
odds = lambda M: np.arange(-M, M + 1, 2)            # M odd
evens = lambda M: np.arange(-M + 1, M, 2)


class Center:
    def __init__(s, path):
        o = json.load(open(path))
        assert Fraction(o["rho"]) == Fraction(41, 1024)
        s.wc = [float(v) for v in o["w"]]
        s.Y = []
        for level in o["Y"]:
            s.Y.append({(j, m): complex(a, b) + complex(c, d) for j, m, a, b, c, d in level})

    def at(s, e, N, Mx):
        """omega and Y_j rho^j, harmonics mu + Mx, for j < N at e in [0, 1/2000]; the file's Y is already scaled"""
        x = (e - 0.00025) / 0.00025
        T = [1.0, x]
        while len(T) < len(s.Y):
            T.append(2 * x * T[-1] - T[-2])
        w = sum(a * t for a, t in zip(s.wc, T))
        Y = np.zeros((N, 2 * Mx + 1), complex)
        for t, level in zip(T, s.Y):
            for (j, m), v in level.items():
                if j < N and abs(m) <= Mx:
                    Y[j, m + Mx] += t * v
        return w, Y


def conv(a, b):
    """product of two harmonic vectors of the same length 2 Mx + 1, cut to it"""
    Mx = len(a) // 2
    return np.convolve(a, b)[Mx:3 * Mx + 1]


class Back:
    """the solution at one e: Y from the center, E, c, Z by the equations, order by order"""
    def __init__(s, center, e, N, Mx):
        s.e, s.N, s.Mx = e, N, Mx
        s.w, Y = center.at(e, N, Mx)
        e1 = e / (1 - e)
        m = np.arange(-Mx, Mx + 1)
        E, c, Z, P, cY = (np.zeros((N, 2 * Mx + 1), complex) for _ in range(5))
        c[0, Mx] = 1
        for j in range(N):
            if j:
                c[j] = sum(conv(E[k], c[j - 1 - k]) for k in range(j)) * RHO / ((1 if mutate == "c" else 2) * j)
            cY[j] = sum(conv(c[k], Y[j - k]) for k in range(j + 1))
            if j:
                Z[j - 1] = 2 * j / (2 * j + 1j * m * s.w) * cY[j] / RHO
            P[j] = sum(conv(Y[k], Y[j - k]) for k in range(j + 1)) / 2
            if j:
                P[j] += e * RHO * sum(conv(Z[k], Z[j - 1 - k]) for k in range(j)) / 2
            E[j] = P[j]
            if j:
                E[j] += e1 * RHO * sum(conv(E[k], P[j - 1 - k] - E[j - 1 - k]) for k in range(j))
            E[j] /= 1 + e1 * (2 * j + 2)
        s.Y, s.E, s.c, s.Z, s.P = Y, E, c, Z, P        # Z[N - 1] is not made

    def residual(s):
        """|(2T + 1 + w d_theta) Y - (1 + e(2T + 1)) cZ| / |Y| over j <= N - 2 and the harmonics well inside"""
        m = np.arange(-s.Mx, s.Mx + 1)
        top = 0.0
        for j in range(s.N - 1):
            cZ = sum(conv(s.c[k], s.Z[j - k]) for k in range(j + 1))
            r = (2 * j + 1 + 1j * m * s.w) * s.Y[j] - (1 + s.e * (2 * j + 1)) * cZ
            top += np.abs(r)[s.Mx // 2:-(s.Mx // 2)].sum()
        return top / np.abs(s.Y).sum()


class Lin:
    """the linearized equations about a Back: apply K(lam) to columns h[j, odd harmonic, column]"""
    def __init__(s, b):
        s.b, s.e, s.w, N, Mx = b, b.e, b.w, b.N, b.Mx
        assert Mx % 2 == 1
        s.o, s.v = odds(Mx), evens(Mx)

        def mats(f, rows, cols):
            d = rows[:, None] - cols[None, :]
            ok = np.abs(d) <= Mx
            out = []
            for k in range(len(f)):
                out.append(np.where(ok, f[k][np.clip(d + Mx, 0, 2 * Mx)], 0))
            return out
        o, v = s.o, s.v
        s.c_oo, s.c_ee = mats(b.c, o, o), mats(b.c, v, v)
        s.Y_oe, s.Z_oe = mats(b.Y, o, v), mats(b.Z, o, v)
        s.Y_eo, s.Z_eo = mats(b.Y, v, o), mats(b.Z, v, o)
        s.E_ee, s.Q_ee = mats(b.E, v, v), mats(b.P - 2 * b.E, v, v)

    def K(s, lam, h, J):
        """(K h)[0..J]; h has powers 0..J, later powers zero; needs b.N >= J + 2"""
        e, e1 = s.e, s.e / (1 - s.e)
        no, nv, n = len(s.o), len(s.v), h.shape[2]
        top = J + 2
        hh = np.zeros((top, no, n), complex)
        hh[:len(h)] = h
        dE, Idc, dc, dZ, dP = (np.zeros((top, k, n), complex) for k in (nv, nv, nv, no, nv))

        def prod(T, X, j):
            """order j of (field T) x (columns X): sum over k of T[k] X[j - k]"""
            out = 0
            for k in range(min(j + 1, len(T))):
                out = out + (T[k] @ X[j - k])
            return out
        o = s.o[:, None]
        for j in range(top):
            if j:
                Idc[j] = RHO * dE[j - 1] / (2 * j)
                dc[j] = prod(s.c_ee, Idc, j)
            dcY = prod(s.c_oo, hh, j) + prod(s.Y_oe, dc, j)
            if j:
                den = 2 * j + (1 if mutate == "B" else 0) + lam + 1j * o * s.w
                dZ[j - 1] = 2 * j / den * dcY / RHO
            if j == top - 1:
                break
            dP[j] = prod(s.Y_eo, hh, j)
            if j:
                dP[j] += e * RHO * prod(s.Z_eo, dZ[:j], j - 1)
            rhs = dP[j].copy()
            if j:
                rhs += e1 * RHO * (prod(s.E_ee, dP[:j], j - 1) + prod(s.Q_ee, dE[:j], j - 1))
            if mutate != "noE":
                dE[j] = rhs / (1 + e1 * (2 * j + 2))
        out = np.zeros((J + 1, no, n), complex)
        for j in range(J + 1):
            dcZ = prod(s.c_oo, dZ, j) + prod(s.Z_oe, dc, j)
            out[j] = (1 + e * (2 * j + 1)) / (2 * j + 1 + lam + 1j * o * s.w) * dcZ
        return out

    def block(s, lam, J, M):
        ib = np.abs(s.o) <= M
        nm = int(ib.sum())
        n = (J + 1) * nm
        h = np.zeros((J + 1, len(s.o), n), complex)
        for j in range(J + 1):
            h[j, np.where(ib)[0], j * nm + np.arange(nm)] = 1
        return np.eye(n) - s.K(lam, h, J)[:, ib].reshape(n, n)


def make(center, e, J=None, M=None, extra=16):
    J = J or int(kw.get("J", 20))
    M = M or int(kw.get("M", 31))
    Mx = M + extra
    return Lin(Back(center, e, J + 2, Mx)), J, M


def cmd_back(center):
    bad = 0
    for e in (0.0, 0.000125, 0.00025, 0.000375, 0.0005):
        b = Back(center, e, 24, 63)
        r = b.residual()
        bad += not r < 1e-11
        print(f"e {e:.6f}  w {b.w:.15f}  residual {r:.1e}")
    print("PASS" if not bad else "FAIL")
    return 1 if bad else 0


def cmd_node(center):
    """the same background fields given to mode_box.Node, applied to the same random columns"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import mode_box as mb
    J, Mx = 14, 47
    rng = np.random.default_rng(5)
    worst = 0.0
    for e in (0.00025, 0.0005):
        b = Back(center, e, J + 2, Mx)
        L = Lin(b)
        e1 = e / (1 - e)

        def times(f, g):
            return np.array([sum(conv(f[k], g[j - k]) for k in range(j + 1)) for j in range(b.N)])

        def up(f):
            out = np.zeros_like(f)
            out[1:] = RHO * f[:-1]
            return out
        unit = np.zeros_like(b.E)
        unit[0, Mx] = 1
        fac = unit + e1 * up(b.E)
        F = dict(c=b.c, W=times(b.c, b.Y), G=times(b.c, b.Z), Y1=times(fac, b.Y), Z1=e * times(fac, up(b.Z)),
                 R1=e1 * up(b.P - 2 * b.E))
        o, v = L.o, L.v
        h = np.zeros((J + 1, len(o), 4), complex)
        keep = np.abs(o) <= 21
        h[:8][:, keep] = rng.normal(size=(8, keep.sum(), 4)) + 1j * rng.normal(size=(8, keep.sum(), 4))
        for lam in (-0.1 + 0.3j, 1.5 + 2.9j, 0.4 - 1.7j):
            mine = L.K(lam, h, J)
            g = mb.Node(F, e, b.w, RHO, o, v, J + 2, lam, 0.0)
            hh = np.zeros((J + 2, len(o), 4), complex)
            hh[:J + 1] = h
            d, z = g.inner(mb.mul(g.T["c"], hh), mb.mul(g.T["Y1"], hh), 0.0, J + 4)
            theirs = g.Kout(d, z, 0.0)[:J + 1]
            diff = np.abs(mine - theirs)[:, keep].sum() / np.abs(mine)[:, keep].sum()
            worst = max(worst, diff)
            print(f"e {e:.5f} lam {lam}: |K h (mine) - K h (Node)| / |K h| = {diff:.1e}")
    ok = worst < 1e-10
    print("PASS" if ok else "FAIL", f"worst {worst:.1e}")
    return 0 if ok else 1


def winding(f, path, tol=0.4, most=14):
    """total change of arg f along the polygon, halving a step until the two halves agree and are small"""
    total, calls, low = 0.0, 0, np.inf
    cache = {}

    def val(z):
        nonlocal calls, low
        if z not in cache:
            calls += 1
            cache[z] = f(z)
            low = min(low, cache[z][1])
        return cache[z][0]

    def step(p, q, fp, fq, depth):
        m = (p + q) / 2
        fm = val(m)
        a, b, c = np.angle(fm / fp), np.angle(fq / fm), np.angle(fq / fp)
        if abs(a) < tol and abs(b) < tol and abs(a + b - c) < 1e-6:
            return a + b
        if depth >= most:
            raise RuntimeError(f"the phase does not settle near {m}")
        return step(p, m, fp, fm, depth + 1) + step(m, q, fm, fq, depth + 1)

    for p, q, n in path:
        pts = [p + (q - p) * i / n for i in range(n + 1)]
        for u, v in zip(pts[:-1], pts[1:]):
            total += step(u, v, val(u), val(v), 0)
    return total, calls, low


def cmd_count(center):
    e = float(Fraction(kw.get("e", "0")))
    a, b = float(kw.get("a", -0.1)), float(kw.get("b", 90))
    L, J, M = make(center, e)
    w = L.w
    d = float(kw.get("shift", 0.5))
    lo, hi = -w + d, w + d                                    # one period 2 i w, the zeros on Im = 0, w inside

    def f(z):
        with np.errstate(all="ignore"):                       # spurious flags from the BLAS on macOS
            sign, logabs = np.linalg.slogdet(L.block(z, J, M))
        assert np.isfinite(logabs) and abs(abs(sign) - 1) < 1e-9, z
        return sign, logabs
    bl, br, tr, tl = complex(a, lo), complex(b, lo), complex(b, hi), complex(a, hi)
    mid = min(3.0 + a, b)
    path = [(bl, complex(mid, lo), 8), (complex(mid, lo), br, 6), (br, tr, 4), (tr, complex(mid, hi), 6),
            (complex(mid, hi), tl, 8), (tl, bl, 40)]
    total, calls, low = winding(f, path)
    n = total / (2 * np.pi)
    want = kw.get("want")
    print(f"e {e:.6f} J {J} M {M} mutate {mutate}: rectangle {a} .. {b} x {lo:.4f} .. {hi:.4f}: "
          f"count {n:.6f}, {calls} determinants, smallest log|det| {low:.2f}")
    if "out" in kw:
        json.dump(dict(e=e, a=a, b=b, J=J, M=M, mutate=mutate, count=n, calls=calls), open(kw["out"], "w"))
    ok = abs(n - round(n)) < 1e-4 and (want is None or round(n) == int(want))
    print("PASS" if ok else "FAIL", f"want {want}")
    return 0 if ok else 1


def cmd_weights(fields):
    """mode_box.py divides a residual by a weight v(y) at each node and bounds it between the nodes by
    La max_n + aliases. That step needs La >= max_y sum_n |L_n(y)| v(y_n)/v(y), L_n the nodes' Lagrange basis."""
    o = np.load(fields)
    w, ec, h = o["w"], float(o["ec"]), float(o["h"])
    N = len(w)
    at = np.cos(np.pi * (2 * np.arange(N) + 1) / (2 * N))
    La = 1.01 * (2 / np.pi * np.log(N) + 1)
    y = np.linspace(-1, 1, 2001)
    others = lambda n: [(y - at[m]) / (at[n] - at[m]) for m in range(N) if m != n]
    L = np.abs(np.array([np.prod(others(n), 0) for n in range(N)]))
    om_y = w @ np.array([np.prod(others(n), 0) for n in range(N)])
    j = np.arange(80)[:, None]                                        # the powers 0 .. N1+1
    weight = lambda e: 1 + e[None] * (2 * j + 1)
    ratio = weight(ec + h * at)[:, :, None] / weight(ec + h * y)[:, None, :]      # [j, node, y]
    S3 = float((ratio.max(0) * L).sum(0).max())                                   # the norm adds the powers first
    a, r, top = float(kw.get("a", -0.1)), float(kw.get("r", 0.13)), float(w.max())
    t = np.linspace(0, top, 401)[:, None]                             # Im lam
    D, worst = 0.0, np.zeros((len(t), N, len(y)))
    for c in (1, 2):
        for k in range(4):
            for m in range(-9, 10):
                Rn = np.abs(2 * k + c + a + 1j * (m * w[None] + t)) - r          # [t, node]
                Ry = np.abs(2 * k + c + a + 1j * (m * om_y[None] + t)) - r       # [t, y]
                use = np.where(Ry >= 0.05, (Rn @ L) / np.maximum(Ry, 0.05), 0.0)
                D = max(D, float(use.max()))
                for i in range(len(t)):                              # each node's largest ratio of this k, m
                    if Ry[i].min() >= 0.05:
                        worst[i] = np.maximum(worst[i], Rn[i][:, None] / Ry[i][None])
    D = max(D, float((worst * L[None]).sum(1).max()))                  # and with the entries added first
    print(f"{N} nodes: Lebesgue constant {L.sum(0).max():.4f}, the program's La {La:.4f}")
    print(f"factor needed: S1, S2 (weight |D| - r) {D:.4f}; S3, Se (weight 1 + e(2j+1)) {S3:.4f}")
    if kw.get("mutate") == "tight":
        La = L.sum(0).max()
    ok = D <= La and S3 <= La
    over = f"S3 {100 * (S3 / La - 1):+.2f}%, S1 and S2 {100 * (D / La - 1):+.2f}%"
    print("PASS" if ok else "FAIL", f"factor over La = {La:.4f}: {over}")
    return 0 if ok else 1


def function(path, name):
    """one top-level function of a file, without importing the file"""
    tree = ast.parse(open(path).read())
    node = next(v for v in tree.body if isinstance(v, ast.FunctionDef) and v.name == name)
    space = {}
    exec(compile(ast.Module(body=[node], type_ignores=[]), path, "exec"), space)
    return space[name]


def fields_of(e, w, Y, Mx):
    """c, W, G, Y1, Z1, R1 and E, Z, P as rows [power, harmonic], the powers already scaled by rho^j"""
    class Given:
        def at(s, *a):
            return w, Y
    b = Back(Given(), e, len(Y), Mx)
    N, e1 = len(Y), e / (1 - e)

    def mul(f, g):
        return np.array([sum(conv(f[k], g[j - k]) for k in range(j + 1)) for j in range(N)])

    def u(f):                                   # times u
        out = np.zeros_like(f)
        out[1:] = RHO * f[:-1]
        return out
    one = lambda f: f + e1 * u(mul(b.E, f))
    out = dict(Y=b.Y, c=b.c, W=mul(b.c, b.Y), Z=b.Z, G=mul(b.c, b.Z), E=b.E, P=b.P,
               Y1=one(b.Y), Z1=e * u(one(b.Z)), R1=e1 * u(b.P - 2 * b.E))
    return {k: v[:-1] for k, v in out.items()}      # Z[N - 1] is not made


def cmd_moved(center):
    moved_by = function(kw["code"], "moved_by")
    e = float(Fraction(kw.get("e", "1/2000")))
    R = float(kw.get("R", "1e-7"))
    N, Mx = int(kw.get("N", 14)), 33
    w, Y = center.at(e, N, Mx)
    base = fields_of(e, w, Y, Mx)
    norm = lambda f: float(np.abs(f).sum())
    n = {k: norm(v) for k, v in base.items()}
    bound = moved_by(n, RHO, e, R, 1 / (1 - 1.01 * R / w))
    names = ("c", "W", "G", "Y1", "Z1", "R1")
    worst = dict.fromkeys(names, 0.0)
    moves = [("w", None, None)] + [("Y", j, m) for j in range(N - 1) for m in range(-Mx, Mx + 1, 2)]
    for kind, j, m in moves:        # to first order the maps are complex-linear in dY, so single terms reach the sup
        Y2, w2 = Y.copy(), w
        if kind == "w":
            w2 = w - R
        else:
            Y2[j, m + Mx] += R
        g = fields_of(e, w2, Y2, Mx)
        for k in names:
            worst[k] = max(worst[k], norm(g[k] - base[k]))
    bad = 0
    for k in names:
        limit = bound[k] * (0.5 if kw.get("mutate") == "low" else 1)
        bad += not worst[k] <= limit * (1 + 1e-6)       # my change is a difference of float64 sums
        ratio = limit / worst[k] if worst[k] else np.inf
        print(f"{k:3s} largest change {worst[k]:.3e}, moved_by {bound[k]:.3e}, bound/change {ratio:.4g}")
    wmin = center.wc[0] - sum(abs(v) for v in center.wc[1:])
    for r in (6.14e-13, 5e-14, 1e-15):
        k_ = 1 / (1 - 1.01 * r / w)
        print(f"R {r:.2e}: k - 1 in float64 {k_ - 1:.4e}, needed R/wmin {r / wmin:.4e}, "
              f"spare of the 1.01 alone {1.01 * r / w - r / wmin:.2e}")
    print("PASS" if not bad else "FAIL")
    return 0 if not bad else 1


def center_terms(poly):
    o = json.load(open(poly))
    return [{(v[0], v[1]): v[2:6] for v in y} for y in o["Y"]], [Fraction(v) for v in o["w"]]


def distance(a, b):
    """a bound of |x1(e) - x2(e)| over the box from the Chebyshev coefficients: |Y| (weighted l1) + |omega|"""
    (Ya, wa), (Yb, wb) = a, b
    assert len(Ya) == len(Yb) == len(wa) == len(wb), "degrees differ"
    total = float(sum(abs(x - y) for x, y in zip(wa, wb)))
    zero = [0.0, 0.0, 0.0, 0.0]
    for ya, yb in zip(Ya, Yb):
        keys = sorted(set(ya) | set(yb))
        u, v = (np.array([y.get(k, zero) for k in keys]) for y in (ya, yb))
        d = (u[:, 0] - v[:, 0] + u[:, 2] - v[:, 2]) + 1j * (u[:, 1] - v[:, 1] + u[:, 3] - v[:, 3])
        total += float(np.abs(d).sum())
    return total


def certificate(path):
    """a box's numbers, from data/nk_box*.json or from the printed verdict of nk_box.py join (a .log file)"""
    text = open(path).read()
    if not path.endswith(".log"):
        return json.loads(text)
    words = r"^CLOSES: every real D from (\d+) to infinity, one solution within (\S+) of the center.*, rho (\S+)$"
    end = re.search(words, text, re.M)
    z = re.search(r"^Z (\S+); \|X'F''\| <= (\S+); r ", text, re.M)
    if not (end and z):
        return dict(closes=False)
    return dict(box=["0", str(Fraction(1, int(end[1]) - 2))], rho=end[3], radius=end[2], closes=True, Z=z[1], C=z[2])


def cmd_cover(poly, files):
    """the records of one line, possibly made with field files about two centers of the same solution"""
    cert = certificate(kw["cert"])
    cert2 = certificate(kw["cert2"]) if "cert2" in kw else None
    first = center_terms(poly)
    wmax = float(first[1][0] + sum(abs(v) for v in first[1][1:])) + float(cert["radius"])
    recs = [json.loads(v) for f in files for v in open(f)]
    if kw.get("mutate") == "drop":
        recs = [v for v in recs if abs(v["l"][1] - wmax / 2) > v["r"]]
    re_ = float(kw["re"])
    bad, shas = [], []
    for name, c in (("fields", cert), ("fields2", cert2)):
        for f in kw[name].split(",") if name in kw else []:
            shas.append(hashlib.sha256(open(f, "rb").read()).hexdigest()[:12])
            o = np.load(f)
            box, R = str(o["box"]).split(), float(o["R"])
            if c is None or c["closes"] is not True:
                bad.append(f"{f}: no closed certificate for its center")
            elif box[:2] != c["box"] or box[box.index("rho") + 1] != c["rho"] or R < float(c["radius"]):
                bad.append(f"{f}: box {box[:2]}, radius {R:.2e} not covered by the certificate")
    same = {tuple(str(v[k]) for k in ("code", "J", "M", "M2", "Lm", "N1", "re", "mutate")) for v in recs}
    if any(v["re"] != re_ or v["mutate"] is not None for v in recs):
        bad.append(f"records of another line or a faulty run: {sorted(same)}")
    if {v["fields"] for v in recs} - set(shas):
        bad.append(f"records of other field files: {sorted({v['fields'] for v in recs} - set(shas))}")
    at, worst, nu = 0.0, 0.0, 0.0
    for v in sorted(recs, key=lambda v: v["l"][1] - v["r"]):
        if v["l"][0] != re_ or v["l"][1] - v["r"] > at + 1e-12:
            bad.append(f"gap at Im {at:.6f} (next disc from {v['l'][1] - v['r']:.6f})")
        at = max(at, v["l"][1] + v["r"] * (1 - 1e-7))
        worst, nu = max(worst, v["near"], v["high"], v["wide"]), max(nu, v["nu"])
    if at < wmax:
        bad.append(f"ends at Im {at:.6f}, omega reaches {wmax:.6f}")
    if not (worst < 1 and nu < 0.9):
        bad.append(f"a column {worst}, nu {nu}")
    per = {s: sum(v["fields"] == s for v in recs) for s in shas}
    codes = sorted({v["code"] for v in recs})
    print(f"Re {re_}: {len(recs)} records {per}, code {codes}, {len(same)} settings, to Im {at:.6f}, "
          f"omega up to {wmax:.6f}, largest column {worst:.4f}, largest nu {nu:.4f}")
    if "fields2" in kw and cert2 is not None and cert2["closes"] is True:
        second = center_terms(kw["poly2"])
        if kw.get("mutate") == "far":
            second[1][0] += Fraction(1, 10 ** 8)
        d, (small, large) = distance(first, second), sorted((float(cert["radius"]), float(cert2["radius"])))
        print(f"centers: distance {d:.3e}, radii {small:.3e} and {large:.3e}: one ball lies in the other if {d + small:.3e} is below the larger")
        if not d + small < large:
            bad.append("the second center may be another solution")
    for b in bad[:6]:
        print(" ", b)
    print("PASS" if not bad else "FAIL")
    return 0 if not bad else 1


def cmd_norms(center, files):
    """X of a record is |F^-1| (column sums) of the program's block J 60, M 31 at the piece's middle"""
    recs = [json.loads(v) for f in files for v in open(f)]
    pick = [recs[int(i)] for i in np.linspace(0, len(recs) - 1, int(kw.get("points", 5)))]
    L, J, M = make(center, float(Fraction(kw.get("e", "1/4000"))))
    worst = 0.0
    for r in pick:
        lam = complex(*r["l"])
        inv = np.linalg.inv(L.block(lam, J, M))
        x = np.abs(inv).sum(0).max()
        worst = max(worst, abs(x / r["X"] - 1))
        print(f"lam {lam:.5f}: |(1-K)^-1| {x:.6e}, record X {r['X']:.6e}, {100 * (x / r['X'] - 1):+.3f}%")
    ok = worst < float(kw.get("tol", 0.01))
    print("PASS" if ok else "FAIL", f"worst {100 * worst:.3f}%")
    return 0 if ok else 1


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    cmd, poly, rest = args[0], args[1], args[2:]
    if cmd == "moved":
        sys.exit(cmd_moved(Center(poly)))
    if cmd == "weights":
        sys.exit(cmd_weights(poly))
    if cmd == "cover":
        sys.exit(cmd_cover(poly, rest))
    center = Center(poly)
    run = dict(back=lambda: cmd_back(center), node=lambda: cmd_node(center), count=lambda: cmd_count(center),
               norms=lambda: cmd_norms(center, rest))[cmd]
    sys.exit(run())
