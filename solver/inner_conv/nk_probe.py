#!/usr/bin/env python3
"""nk_probe.py: try to break nk_cert.py's bounds (#361) with the exact derivative in balls.

A certificate run is made and its X', center and column bounds are kept (--state=FILE, made if missing). F, F' and F'' are
then computed again here, sharing no code with nk_cert.py: c = exp((1/4) int Y^2) comes from the recursion p c_p = sum k q_k
c_(p-k), the products run over boxes of --P powers and --H harmonics beyond the column, and X' is applied in balls.

    nk_probe.py --state=FILE [--mutate=dropie|half|swap|i2|smallbox] [--P=150] [--H=160] [--procs=4] [--csv=FILE] [--only=block|d2|fd|box|stale] START J M [nk_cert.py's options]

--only=stale exits 1 when the residual the run used for R is not that of its final center, as with --its=1.

The tables of the review are written by the commands below, from this directory. START is a conv.py state with 21 harmonics and
46 powers, and C the center made from it by
nk_cert.py START 56 29 --M2=95 --rho=39/1024 --Jc=90 --Mc=51 --goal=1e-14 --save=C

    nk_probe.py --state=p41.pkl --csv=data/nk_probe.csv C 50 27 --M2=85 --rho=41/1024 --Jc=90 --Mc=51 --goal=1e-14
    nk_probe.py --state=p39.pkl --csv=data/nk_probe.csv C 56 29 --M2=95 --rho=39/1024 --Jc=90 --Mc=51 --goal=1e-14
    nk_probe.py --state=p41.pkl --csv=data/nk_probe.csv --only=block --mutate=half|swap|dropie C 50 27 ... (as above)
    nk_probe.py --state=p41.pkl --csv=data/nk_probe.csv --only=fd --mutate=dropie|i2 C 50 27 ...
    nk_probe.py --state=its1.pkl --csv=data/nk_probe.csv --only=stale START 30 15 --its=1

and data/nk_review_runs.csv, the reruns of nk_cert.py, by  nk_probe.py --collect=DIR --csv=data/nk_review_runs.csv  from the logs
run_NAME.log in DIR (their first line is the command, rerun.rc holds the exit codes), which also exits 1 when two enclosures of
Delta do not overlap (--mutate=apart must).

Exit 0 when every ratio |exact| / bound is at most 1 and the checks of the derivative pass, 1 otherwise. Mutations, each of
which must exit 1: dropie drops the term I_e cZ of the derivative; half halves every bound whose ratio is above 0.5; swap
swaps two rows of X'; i2 drops int hk/2 from the second derivative, which the difference quotient must catch.

--only=box compares a few columns on two boxes, and exits 1 when they differ by more than 1e-6; with --mutate=smallbox the
first box is too small and it must."""
import json
import multiprocessing as mp
import os
import pickle
import random
import re
import subprocess
import sys
import time

from flint import acb, acb_mat, acb_poly, arb, ctx, fmpz

ctx.prec = 160
HERE = os.path.dirname(os.path.abspath(__file__))
T0 = time.time()
say = lambda *v: print(f"[{time.time() - T0:5.0f} s]", *v, flush=True)


# ---------------------------------------------------------------- the certificate run

def exact(x):
    m, e = x.man_exp(); return int(m), int(e)


def unexact(t): return arb(fmpz(t[0])) * arb(2) ** t[1]


def capture(state, args):
    """run nk_cert.main in this process and keep what it computed"""
    sys.argv = ["nk_cert.py", *args]; sys.path.insert(0, HERE)
    import nk_cert as C
    got = {}; skipped = dict(A=[0, 0.0], B=[0, 0.0])

    def counting(name, fn):
        def g(f, *a):
            for x in f.p.coeffs():
                if not x != 0 and not x == 0:                        # a ball holding 0 that is not 0: nk_cert leaves it unmultiplied
                    skipped[name][0] += 1; skipped[name][1] = max(skipped[name][1], float(abs(x).abs_upper()))
            return fn(f, *a)
        return g

    A0, B0 = C.apply_A, C.apply_B; C.apply_A, C.apply_B = counting("A", A0), counting("B", B0)
    mon = sys.monitoring; mon.use_tool_id(2, "probe")

    def on_return(code, offset, value): got.update(sys._getframe(1).f_locals); got["code"] = value

    mon.register_callback(2, mon.events.PY_RETURN, on_return); mon.set_local_events(2, C.main.__code__, mon.events.PY_RETURN)
    C.main(); C.apply_A, C.apply_B = A0, B0
    w = got["w"]; f = C.fields(C.Fld.of(got["Ya"], got["Mc"]), w, got["rho"], got["N"], got["L"]); again = C.apply_A(f[3], w).rows()
    stale = max(float(abs(x - y).mid()) for p, q in zip(again, got["AG"].rows()) for x, y in zip(p, q))     # is the residual that of the final (Y, w)?
    S = {k: got[k] for k in "X n J M J1 M2 Jc Mc KAPPA rf Zc ji mc high wide zw C2 r Z_ R code".split()}
    S.update(Ya=[[(exact(z.real.mid()), exact(z.imag.mid())) for z in p] for p in got["Ya"]], w=exact(w.mid()), skipped=skipped, stale=stale, args=args)
    pickle.dump(S, open(state, "wb"))


# ---------------------------------------------------------------- the exact map, on boxes

class Fl:
    """rows[k][i]: the coefficient of u^(p0 + k) e^(i (mc - h + i) theta), times rho^(p0 + k)"""
    def __init__(s, p0, mc, rows): s.p0, s.mc, s.rows, s.h = p0, mc, rows, len(rows[0]) // 2


def mul(a, b, P, H):
    h = a.h + b.h; W = 2 * h + 1; n = len(a.rows) + len(b.rows) - 1
    flat = lambda f: acb_poly([x for r in f.rows for x in r + [0] * (W - len(r))])
    c = (flat(a) * flat(b)).coeffs(); c += [acb(0)] * (n * W - len(c))
    d = max(0, h - H)
    return Fl(a.p0 + b.p0, a.mc + b.mc, [c[k * W + d:(k + 1) * W - d] for k in range(min(n, P))])


def add(*fs):
    p0 = min(f.p0 for f in fs); n = max(f.p0 + len(f.rows) for f in fs) - p0; h = max(f.h for f in fs); mc = fs[0].mc
    assert all(f.mc == mc for f in fs)
    out = [[acb(0)] * (2 * h + 1) for _ in range(n)]
    for f in fs:
        for k, r in enumerate(f.rows):
            row = out[f.p0 - p0 + k]
            for i, x in enumerate(r): row[h - f.h + i] += x
    return Fl(p0, mc, out)


def diag(f, fn, down=0):
    """multiply the coefficient (p, m) by fn(p, m); down = 1 lowers the power by one and drops the power 0"""
    rows = []; p0 = f.p0
    for k, r in enumerate(f.rows):
        p = f.p0 + k
        if down and p == 0: continue
        rows.append([x if x == 0 else x * fn(p, f.mc - f.h + i) for i, x in enumerate(r)])
    if down: p0 = max(f.p0 - 1, 0)
    return Fl(p0, f.mc, rows)


class Model:
    def __init__(s, S, P, H, mutate=None, small=None):
        s.S, s.P, s.H, s.mutate = S, P, H, mutate
        s.rho = arb(S["rf"]); s.w = unexact(S["w"])
        s.Ya = [[acb(unexact(a), unexact(b)) for a, b in p] for p in S["Ya"]]
        s.J, s.M, s.n, s.KAPPA = S["J"], S["M"], S["n"], S["KAPPA"]
        s.mo = [m for m in range(-s.M, s.M + 1) if m % 2]
        s.X = None
        if small is None: s.fields()

    # the operators and their derivatives in w
    def A(s, f, d=0):
        def fn(p, m):
            z = acb(2 * p + 1, m * s.w)
            return 1 / z if d == 0 else (acb(0, -m) / z ** 2 if d == 1 else acb(-2 * m * m) / (z * z * z))
        return diag(f, fn)

    def B(s, f, d=0):
        def fn(p, m):
            z = acb(2 * p, m * s.w)
            v = 1 / z if d == 0 else (acb(0, -m) / (z * z) if d == 1 else acb(-2 * m * m) / (z * z * z))
            return v * (2 * p) / s.rho
        return diag(f, fn, down=1)

    def mul(s, a, b): return mul(a, b, s.P, s.H)

    def exp_quarter(s, Y):
        """c = exp((1/4) int Y^2), power by power"""
        H, P = s.H, s.P + 1; Y2 = mul(Y, Y, 10 ** 6, 10 ** 6); hq = Y2.h
        q = {p: acb_poly([x * s.rho / (4 * p) for x in Y2.rows[p - 1]]) for p in range(1, min(P, len(Y2.rows) + 1))}
        one = [acb(0)] * (2 * H + 1); one[H] = acb(1); c = [one]; cp = [acb_poly(one)]
        for p in range(1, P):
            t = acb_poly([])
            for k in range(1, p + 1):
                if k in q: t += q[k] * cp[p - k] * k
            v = t.coeffs(); v += [acb(0)] * (hq + 2 * H + 1 - len(v)); v = [x / p for x in v[hq:hq + 2 * H + 1]]
            c.append(v); cp.append(acb_poly(v))
        return Fl(0, 0, c)

    def build(s, Ya, P):
        Y = Fl(0, 0, [list(r) for r in Ya]); c = s.exp_quarter(Y); W = mul(c, Y, P + 1, s.H); Z = s.B(W); G = mul(c, Z, P, s.H)
        return Y, c, W, Z, G

    def fields(s):
        s.Y, c, s.W, s.Z, s.G = s.build(s.Ya, s.P); s.c = Fl(0, 0, c.rows[:s.P])

    # monomials: a unit vector (j, mu) has the scaled coefficient 1
    def mono(s, j, mu): return Fl(j, mu, [[acb(1)]])
    def I(s, j, mu):
        """(1/2) int Y e"""
        return Fl(j + 1, mu, [[x * s.rho / (2 * (j + a + 1)) for x in r] for a, r in enumerate(s.Y.rows)])
    def cm(s, j, mu): return Fl(j, mu, s.c.rows)
    def shifted(s, f, mu): return Fl(f.p0, mu, f.rows)

    def Kin(s, j, mu):
        """DG[e] before A: I_e cZ + c B(I_e W + c e)"""
        I = s.I(j, mu); inner = s.B(add(s.mul(I, s.W), s.cm(j, mu))); t3 = s.mul(s.c, inner)
        return t3 if s.mutate == "dropie" else add(s.mul(I, s.G), t3)

    def K(s, j, mu): return s.A(s.Kin(j, mu))

    def split(s, f):
        """(the block part as a vector, the norm of the rest)"""
        v = [acb(0)] * s.n; rest = arb(0); nm = len(s.mo); half = (s.M + 1) // 2 * 2 - 1
        for k, r in enumerate(f.rows):
            p = f.p0 + k
            for i, x in enumerate(r):
                m = f.mc - f.h + i
                if x == 0: continue
                if p <= s.J and abs(m) <= s.M and m % 2: v[p * nm + (m + half) // 2] = x
                else: rest += abs(x)
        return v, rest

    def Xapply(s, v, phase=0):
        if s.X is None:
            X = s.S["X"].copy()
            if s.mutate == "swap": X[[s.M // 2 + 1, s.M // 2 + 2]] = X[[s.M // 2 + 2, s.M // 2 + 1]]
            s.X = acb_mat([[acb(z.real, z.imag) for z in row] for row in X.tolist()])
        y = s.X * acb_mat([[x] for x in v] + [[acb(phase)]])
        return [y[i, 0] for i in range(s.n + 1)]

    def norm_X(s, v, rest, phase=0, minus=None, minus_w=0):
        """|u - X'(v, phase)| on the block and w, plus the rest; u = the unit vector at block index minus, or w"""
        y = s.Xapply(v, phase)
        if minus is not None: y[minus] -= 1
        y[s.n] -= minus_w
        return (sum((abs(x) for x in y[:s.n]), arb(0)) + s.KAPPA * abs(y[s.n]) + rest)

    def column(s, j, mu):
        """|(1 - X' F'(x0)) e|"""
        v, rest = s.split(s.K(j, mu)); nm = len(s.mo); minus = None; v = [-x for x in v]
        if j <= s.J and abs(mu) <= s.M:
            minus = j * nm + s.mo.index(mu); v[minus] += 1
        return s.norm_X(v, rest, int(j == 0 and abs(mu) == 1), minus=minus)

    def column_w(s):
        f = add(s.A(s.G, 1), s.A(s.mul(s.c, s.B(s.W, 1))))                                 # dG/dw, F_w = -dG/dw
        v, rest = s.split(f); return s.norm_X([-x for x in v], rest, minus_w=1) / s.KAPPA

    def D2G(s, a, b):
        """G''[a, b] for a, b a monomial (j, mu) or 'w', G = A(c B(cY))"""
        if a == "w" and b != "w": a, b = b, a
        if a == "w":
            return add(s.A(s.G, 2), s.A(s.mul(s.c, s.B(s.W, 1)), 1), s.A(s.mul(s.c, s.B(s.W, 1)), 1), s.A(s.mul(s.c, s.B(s.W, 2))))
        if b == "w":
            I = s.I(*a); inner = add(s.mul(I, s.W), s.cm(*a))
            return add(s.A(s.Kin(*a), 1), s.A(add(s.mul(I, s.mul(s.c, s.B(s.W, 1))), s.mul(s.c, s.B(inner, 1)))))
        (j, mu), (i, nu) = a, b
        Ia, Ib = s.I(j, mu), s.I(i, nu); both = s.mul(Ia, Ib)
        if s.mutate != "i2": both = add(both, Fl(j + i + 1, mu + nu, [[acb(s.rho / (2 * (j + i + 1)))]]))
        Ha = s.B(add(s.mul(Ia, s.W), s.cm(j, mu))); Hb = s.B(add(s.mul(Ib, s.W), s.cm(i, nu)))
        cb = Fl(i, nu, s.c.rows); ca = Fl(j, mu, s.c.rows)
        inner = add(s.mul(both, s.W), s.mul(Ia, cb), s.mul(Ib, ca))
        return s.A(add(s.mul(both, s.G), s.mul(Ia, s.mul(s.c, Hb)), s.mul(Ib, s.mul(s.c, Ha)), s.mul(s.c, s.B(inner))))

    def second(s, a, b):
        """|X' F''[a, b]| for unit a, b"""
        v, rest = s.split(s.D2G(a, b)); n = s.norm_X(v, rest)
        return n / s.KAPPA ** ((a == "w") + (b == "w"))


# ---------------------------------------------------------------- the checks of the derivative against difference quotients

def fd_check(S, mutate):
    """G at x0 + t a + s b on a small box, against K, the w column and G''"""
    m = Model(S, 44, 56, mutate, small=True); m.Y, c, m.W, m.Z, m.G = m.build(m.Ya[:25], 44); m.c = Fl(0, 0, c.rows[:44])
    Ya = m.Ya[:25]; w0 = m.w; eps = arb(10) ** -14

    def G(da, db=None, ta=0, tb=0):
        Y = [list(r) for r in Ya]; m.w = w0
        for d, t in ((da, ta), (db, tb)):
            if d == "w": m.w += t * eps
            elif d is not None and t: Y[d[0]][d[1] + S["Mc"]] += t * eps
        _, c, W, Z, g = m.build(Y, 44); out = m.A(g); m.w = w0; return out

    def diff(f, g):
        """the largest difference over powers below 20 and harmonics to 15, relative to the largest coefficient"""
        at = lambda f, p, k: f.rows[p - f.p0][k - f.mc + f.h] if 0 <= p - f.p0 < len(f.rows) and abs(k - f.mc) <= f.h else acb(0)
        d = max(float(abs(at(f, p, k) - at(g, p, k)).mid()) for p in range(20) for k in range(-15, 16))
        return d / max(float(abs(at(g, p, k)).mid()) for p in range(20) for k in range(-15, 16))

    def combo(terms):
        """add fields with different harmonic centers"""
        hs = max(abs(f.mc) + f.h for _, f in terms); out = []
        for t, f in terms:
            out.append(Fl(f.p0, 0, [[acb(0)] * (hs + f.mc - f.h) + [t * x for x in r] + [acb(0)] * (hs - f.mc - f.h) for r in f.rows]))
        return add(*out)

    res = {}
    for name, a in (("e(0,1)", (0, 1)), ("e(3,-5)", (3, -5)), ("w", "w")):
        q = combo([(1 / (2 * eps), G(a, ta=1)), (-1 / (2 * eps), G(a, ta=-1))])
        an = add(m.A(m.G, 1), m.A(m.mul(m.c, m.B(m.W, 1)))) if a == "w" else m.K(*a)
        res["F' " + name] = diff(combo([(1, an)]), q)
    for name, a, b in (("e(0,1) e(0,1)", (0, 1), (0, 1)), ("e(0,1) e(2,-3)", (0, 1), (2, -3)), ("e(1,3) w", (1, 3), "w"), ("w w", "w", "w")):
        if a == b:
            q = combo([(1 / eps ** 2, G(a, ta=1)), (-2 / eps ** 2, G(a)), (1 / eps ** 2, G(a, ta=-1))])
        else:
            q = combo([(t * u / (4 * eps ** 2), G(a, b, t, u)) for t in (1, -1) for u in (1, -1)])
        res["F'' " + name] = diff(combo([(1, m.D2G(a, b))]), q)
    return res


# ---------------------------------------------------------------- the probe

def bound_of(S, j, mu):
    a = abs(mu)
    if j > S["J1"]: return float(S["high"])
    if a > S["M2"]: return float(S["wide"])
    mi = (S["M2"] + 1) // 2; i = j * mi + (a - 1) // 2
    assert S["ji"][i] == j and S["mc"][i] == a
    return float(S["Zc"][i])


def columns(S, only):
    """(class, j, mu), random, and the two where the certificate's own bound is largest"""
    R = random.Random(361); J, M, M2 = S["J"], S["M"], S["M2"]; J1 = J + 1
    odd = lambda lo, hi: R.choice(range(lo | 1, hi + 1, 2)) * R.choice((1, -1))
    mi = (M2 + 1) // 2
    inside = [i for i in range(len(S["ji"])) if S["ji"][i] <= J and S["mc"][i] <= M]
    outside = [i for i in range(len(S["ji"])) if i not in set(inside)]
    worst = lambda ix: max(ix, key=lambda i: S["Zc"][i])
    out = []
    w = worst(inside); out.append(("block", int(S["ji"][w]), int(S["mc"][w])))
    out += [("block", 0, 1), ("block", 0, -1), ("block", J, 1)]
    out += [("block", R.randint(0, J), odd(1, M)) for _ in range(80)]
    if only == "block": return out[:24]
    w = worst(outside); out.append(("next to the block", int(S["ji"][w]), int(S["mc"][w])))
    out += [("next to the block", J1, odd(1, M2)) for _ in range(25)]
    out += [("next to the block", R.randint(0, J1), odd(M + 2, M2)) for _ in range(35)]
    out += [("|mu| just above M2", J1, M2 + 2), ("|mu| just above M2", 0, M2 + 2)]
    out += [("|mu| just above M2", R.choice((0, 1, J1, R.randint(0, J1))), odd(M2 + 2, M2 + 12)) for _ in range(30)]
    out += [("|mu| far above M2", R.randint(0, J1), odd(3 * M2, 40 * M2)) for _ in range(30)]
    out += [("j just above J+1", J + 2, 1), ("j just above J+1", J + 2, -1)]
    out += [("j just above J+1", R.randint(J + 2, J + 6), odd(1, M2)) for _ in range(30)]
    out += [("j far above J+1", R.randint(4 * J, 30 * J), odd(1, 3 * M2)) for _ in range(20)]
    return out


def pairs(S):
    R = random.Random(3612); J, M = S["J"], S["M"]
    odd = lambda hi: R.choice(range(1, hi + 1, 2)) * R.choice((1, -1))
    mono = lambda J_, M_: (R.randint(0, J_), odd(M_))
    out = [((0, 1), (0, 1)), ((0, 1), (0, -1)), ((0, 1), "w"), ((0, -1), "w"), ("w", "w"), ((J, 1), (J, 1))]
    out += [(mono(2, 7), mono(2, 7)) for _ in range(30)]
    out += [(mono(J, M), mono(J, M)) for _ in range(30)]
    out += [(mono(3, 2 * S["M2"]), mono(J + 20, M)) for _ in range(15)]
    out += [(mono(2, 7), "w") for _ in range(10)] + [(mono(J, M), "w") for _ in range(10)]
    return out


MODEL = None


def one_column(c): cls, j, mu = c; return cls, j, mu, float(MODEL.column(j, mu).abs_upper())
def one_pair(p): return p, float(MODEL.second(*p).abs_upper())


PRINTED = {"A_all.md row 1": "[1.6438937451 +/- 3.7e-11]", "A_all.md row 2": "[1.6438937451 +/- 5.6e-11]", "A_all.md row 3": "[1.64389375 +/- 8.3e-9]",
           "the stored D = infinity value": "1.64389374512536"}


def collect(folder, path, mutate=None):
    """the logs of the reruns of nk_cert.py as a table; 1 when the Delta of two runs that close, or of one and a printed value, do not overlap"""
    rc = dict(l.split()[0:3:2] for l in open(os.path.join(folder, "rerun.rc")))
    pat = dict(R=r"; R (\S+)$", Z=r"  Z = (\S+)$", C=r"\|X' F''\| (\S+);", r=r"; r (\S+):", Delta=r"Delta = (.*)$", X=r"\|X\| (\S+?);")
    with open(path, "w") as f:
        f.write("run,command,exit,|X'|,R,Z,C,r,Delta\n")
        for name, code in rc.items():
            text = open(os.path.join(folder, f"run_{name}.log")).read(); cmd = text.splitlines()[0].split(": ", 1)[1].replace(folder.rstrip("/") + "/", "").replace("start/", "")
            v = {k: (m[-1] if (m := re.findall(p, text, re.M)) else "") for k, p in pat.items()}
            f.write(",".join([name, cmd, code, v["X"], v["R"], v["Z"], v["C"], v["r"], v["Delta"]]) + "\n")
    balls = {k: arb(v) for k, v in PRINTED.items()}
    for row in open(path).read().splitlines()[1:]:
        cell = row.split(",")
        if cell[2] == "0": balls[cell[0]] = arb(cell[-1])
    if mutate == "apart": balls[next(iter(k for k in balls if k not in PRINTED))] += arb("1e-6")
    apart = [(a, b) for a in balls for b in balls if a < b and not balls[a].overlaps(balls[b])]
    print(f"Delta: {len(balls)} balls, {len(apart)} pairs that do not overlap" + "".join(f"; {a} and {b}" for a, b in apart[:4]))
    return 1 if apart else 0


def main():
    global MODEL
    mine = ("state", "mutate", "P", "H", "procs", "csv", "only", "collect", "capture")
    kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--") and v[2:].split("=")[0] in mine)
    rest = [v for v in sys.argv[1:] if not (v.startswith("--") and v[2:].split("=")[0] in mine)]
    if "collect" in kw: return collect(kw["collect"], kw["csv"], kw.get("mutate"))
    if "capture" in kw: capture(kw["capture"], rest); return 0
    state, mutate, only = kw["state"], kw.get("mutate"), kw.get("only")
    if not os.path.exists(state): subprocess.run([sys.executable, os.path.abspath(__file__), "--capture=" + state, *rest], check=True)
    S = pickle.load(open(state, "rb"))
    say(f"the run: nk_cert.py {' '.join(a if '/' not in a or a.startswith('--rho') else os.path.basename(a) for a in S['args'])}: exit {S['code']}, Z {S['Z_']:.4f}, R {S['R']:.2e}, C {S['C2']:.2e}, r {S['r']:.2e}")
    say(f"balls holding 0 that nk_cert left unmultiplied: {S['skipped']['A'][0]} in apply_A (largest {S['skipped']['A'][1]:.1e}), {S['skipped']['B'][0]} in apply_B (largest {S['skipped']['B'][1]:.1e})")
    say(f"A(cZ) behind the run's R differs from A(cZ) at its final (Y, w) by at most {S['stale']:.1e}")
    bad = []; csv = []
    csv.append(("balls holding 0 left unmultiplied", S["skipped"]["A"][0] + S["skipped"]["B"][0], max(S["skipped"]["A"][1], S["skipped"]["B"][1]), "", ""))
    csv.append(("A(cZ) behind R minus A(cZ) at the final center", 1, S["stale"], "", ""))
    if only == "stale":
        if not S["stale"] < 1e-20: bad.append("R is the residual of an earlier center")
        return report(kw, S, bad, csv)
    if only in (None, "fd"):
        for name, d in fd_check(S, mutate).items():
            say(f"difference quotient, {name}: relative difference {d:.1e}")
            if not d < 1e-8: bad.append("derivative " + name)
            csv.append(("difference quotient " + name.replace(",", ";"), 1, d, "", ""))
    if only == "fd": return report(kw, S, bad, csv)
    if only == "box":
        small = Model(S, 20, 30) if mutate == "smallbox" else Model(S, int(kw.get("P", 150)), int(kw.get("H", 160)))
        large = Model(S, int(kw.get("P", 150)) + 50, int(kw.get("H", 160)) + 60)
        J, M2 = S["J"], S["M2"]
        for j, mu in ((0, 1), (J, 1), (J + 1, 1), (41, -33), (J + 1, M2 + 2), (J + 2, 1)):
            a, b = float(small.column(j, mu).mid()), float(large.column(j, mu).mid()); d = abs(a - b) / b
            say(f"column j {j}, mu {mu}: {a:.12g} on the box, {b:.12g} on the box with 50 more powers and 60 more harmonics, relative difference {d:.1e}")
            if not d < 1e-6: bad.append(f"box at j {j}, mu {mu}")
        return report(kw, S, bad, csv)
    MODEL = Model(S, int(kw.get("P", 150)), int(kw.get("H", 160)), mutate)
    say(f"fields to power {MODEL.P} and harmonic {MODEL.H}; |cZ| on this box {float(sum((abs(x) for r in MODEL.G.rows for x in r), arb(0)).mid()):.3f}")
    # the residual and the reality of the center
    v, out = MODEL.split(add(Fl(0, 0, [r for r in MODEL.Y.rows]), diag(MODEL.A(MODEL.G), lambda p, m: acb(-1))))
    Mc = S["Mc"]; Rn = float(MODEL.norm_X(v, out, MODEL.Ya[0][Mc + 1] + MODEL.Ya[0][Mc - 1]).abs_upper()); say(f"|X' F(x0)| here {Rn:.3e}, the run's R {S['R']:.3e}, ratio {Rn / S['R']:.4f}")
    if not Rn <= S["R"]: bad.append("R")
    csv.append(("R", 1, Rn / S["R"], "", ""))
    sym = all(MODEL.Ya[j][Mc + m] == MODEL.Ya[j][Mc - m].conjugate() for j in range(len(MODEL.Ya)) for m in range(Mc + 1))
    n = S["n"]; nm = len(MODEL.mo); g = [j * nm + (nm - 1 - i) for j in range(S["J"] + 1) for i in range(nm)] + [n]
    symX = bool((S["X"][g][:, g].conj() == S["X"]).all())
    say(f"the center is its own reflection, exactly: {sym}; X' commutes with the reflection, exactly: {symX}")
    if not (sym and symX): bad.append("reflection")
    pool = mp.get_context("fork").Pool(int(kw.get("procs", 4)))
    res = []
    if only != "d2":
        cols = columns(S, only); zw = MODEL.column_w()
        res = [("column of w", -1, 0, float(zw.abs_upper()), float(S["zw"]))]
        res += [(c, j, mu, v, bound_of(S, j, mu)) for c, j, mu, v in pool.map(one_column, cols, chunksize=1)]
        for cls in dict.fromkeys(r[0] for r in res):
            rs = [r for r in res if r[0] == cls]
            ratio = lambda r: r[3] / (r[4] / 2 if mutate == "half" and r[3] / r[4] > 0.5 else r[4])
            top = max(rs, key=ratio); over = sum(ratio(r) > 1 for r in rs)
            say(f"{cls:22s} {len(rs):4d} columns: largest ratio {ratio(top):.7f} at j {top[1]}, mu {top[2]} (|(1-X'F')e| {top[3]:.6g}, bound {top[4]:.6g}); over 1: {over}")
            if over: bad.append(cls)
            csv.append((cls, len(rs), ratio(top), *(("", "") if cls == "column of w" else top[1:3]), over))
    if only in (None, "d2"):
        pr = pairs(S); got = pool.map(one_pair, pr, chunksize=1)
        top = max(got, key=lambda t: t[1]); ratio = top[1] / S["C2"]
        say(f"{'second derivative':22s} {len(got):4d} pairs: largest |X'F''[h,k]| / C = {ratio:.3e} at h {top[0][0]}, k {top[0][1]} (C {S['C2']:.3e})")
        if not ratio <= 1: bad.append("C")
        csv.append(("second derivative", len(got), ratio, str(top[0][0]).replace(",", ";"), str(top[0][1]).replace(",", ";")))
    pool.close()
    return report(kw, S, bad, csv)


def report(kw, S, bad, csv):
    if "csv" in kw:
        new = not os.path.exists(kw["csv"])
        with open(kw["csv"], "a") as f:
            if new: f.write("rho,J,M,M2,mutate,class,count,ratio_or_difference,at_j_or_h,at_mu_or_k,over_1\n")
            for row in csv: f.write(f"{S['rf']},{S['J']},{S['M']},{S['M2']},{kw.get('mutate', '')},{row[0]},{row[1]},{row[2]:.7g},{row[3]},{row[4]},{row[5] if len(row) > 5 else ''}\n")
    say("FAILS: " + ", ".join(bad) if bad else "PASSES: nothing above its bound")
    return 1 if bad else 0


if __name__ == "__main__": sys.exit(main())
