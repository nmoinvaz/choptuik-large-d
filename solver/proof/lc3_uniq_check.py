#!/usr/bin/env python3
"""Lemma LC(3), uniqueness for every n >= e^15 (#364, proof/LC3_uniq.md): the Lipschitz matrix of T_n at the h of ln n = 15.

The code under test is b8m3_lc.py / b8m_lc.py / b8m_bounds.py / b8_alg.py, imported and unedited. The n of a bound enters
(proof/LC3_uniq.md 1) (i) as terms c n^e with e <= 0, which `term_sup` takes at the left end n_a of an interval and refuses
when e > 0, (ii) through closed forms taken at n_a (n/(n-1), X^2/n, rho_max, nf/n + phi_d, r4's n^(K+1-j) with j >= K+1),
and (iii) through the numbers of `known_lc` (2739 coefficients) and `kernel_lc` (11 scalars). This script covers (iii) by
interval arithmetic: for each sub-interval [a, b] of ln n in [15, 201] it builds the geometry with n a ball, so every upper
(lower) coefficient is at least (at most) its value at every n in [a, b]. The worst case over the sub-intervals of a group is
injected into the point run at the group's left end, and `improve_lc` (closure) and `lipschitz` (the 40 x 40 secant matrix)
are run on it. By the monotonicity lemma (LC3_uniq.md 3) the group's matrix then bounds the Lipschitz constants of T_n for
every n in the group, in the norm of the group's class (h, the derivative bounds D0 of pass 1, hp). theta < 1 for every group
is the contraction. The tail ln n >= 200 is the group `tail` plus the monotonicity of the closed forms (LC3_uniq.md 4).

    python3 lc3_uniq_check.py repro [--procs=2]       closure + Lipschitz at ln n = 15 and 20 with their own h: theta 0.670, 0.1945
    python3 lc3_uniq_check.py factors                 the n-dependent inputs at ln n = 15 ... 1000: directions, violations
    python3 lc3_uniq_check.py intervals [--cache=DIR] [--procs=3] [--groups=0,1,...] [--out=FILE]
                                                      the cover of [15, 201], dominance at interior points, closure, theta per group
    python3 lc3_uniq_check.py tail [--cache=DIR]      points ln n = 300 ... 1e6 against the `tail` group's constants
    python3 lc3_uniq_check.py csv data/lc3_uniq.csv OUT.json [...]    the per-group rows of data/lc3_uniq.csv from `intervals --out`
    --mutate=NAME (each exits 1): sign_exp (n^e with e flipped in term_sup), gap (one sub-interval dropped from the cover),
        no_interval (the right end's point values instead of the ball), wrong_dir (a lower-type kernel scalar taken from the
        upper end of the ball), theta15 (the first group's matrix times 1.7), h_low (h of ln n = 15 divided by 3)
Exit 0 only if every group has theta < 1, the closure P(h) < h, the cover has no gap and the dominance tests pass.
Needs python-flint 0.9.0; no 80-bit longdouble. The cache holds one JSON per sub-interval (exact numbers as integer pairs).
"""
import json
import math
import os
import sys
import time
from decimal import Decimal
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate", "")
sys.argv = [sys.argv[0]]
sys.path.insert(0, HERE)
from flint import arb, ctx                      # noqa: E402
import b8m3_lc as L3                            # noqa: E402
import b8m_lc as LC                             # noqa: E402
import b8_alg as E                              # noqa: E402

K_ORD, BOX, GAMMA0, OUTER = 4, "uniq", "0.3", "arc"

# the class constants of ln n = 15 (`b8m3_lc.py lip 15`, record `hyp`), rounded up to 6 digits; Lemma LC(3)'s h
H15 = {"V.N0": "1.41026E+8", "V.Na": "1.44993E+8", "V.L": "1.44192E+8", "V.Nb": "1.48324E+8", "V.F": "2.89202E+8",
       "S.N0": "26417.7", "S.Na": "2.63703E+6", "S.L": "2.26080E+6", "S.Nb": "4.86121E+6", "S.F": "9.80903E+7",
       "b.N0": "74.8770", "b.Na": "261976", "b.L": "12970.8", "b.Nb": "1.58730E+6", "b.F": "1.00146E+7",
       "c.N0": "2.45526E+7", "c.Na": "2.46127E+7", "c.L": "313.882", "c.Nb": "2.48338E+7", "c.F": "2.64206E+7",
       "Sp": "4.52809E+7"}

# kernel scalars that bound from above (rise the bound when larger) and from below (divisors)
KC_UP = ("gN0", "gNa", "gNb", "gF", "KF", "HF", "etaL", "c1")
KC_LO = ("sstar", "NF", "NL")


def breakpoints():
    """the cover of ln n in [15, 201]: contiguous decimal breakpoints, widths 0.02 / 0.05 / 0.2 / 0.5"""
    bp = [Decimal(15)]
    for hi, w in ((Decimal(17), Decimal("0.02")), (Decimal(25), Decimal("0.05")), (Decimal(45), Decimal("0.2")),
                  (Decimal(201), Decimal("0.5"))):
        while bp[-1] < hi:
            bp.append(min(bp[-1] + w, hi))
    return [Decimal(format(b.normalize(), "f")) for b in bp]


GROUPS = [("15", "15.5"), ("15.5", "16"), ("16", "17"), ("17", "20"), ("20", "30"), ("30", "50"), ("50", "100"),
          ("100", "200"), ("200", "201")]     # the last is the tail seed: n >= e^200 by LC3_uniq.md 4


def setup():
    ctx.prec = L3.AT.BF.PREC
    at = L3.atoms_for(3, K_ORD, BOX)[0]
    return at


_AT = []


def atoms():
    if not _AT:
        _AT.append(setup())
    return _AT[0]


# --------------------------------------------------------------------------------------- exact numbers and the flat form
def a2t(x):
    m, e = arb(x).man_exp()
    return (int(m), int(e))


def t2a(t):
    return arb(int(t[0])) * arb(2) ** int(t[1])


def walk(o, path, out, kind="up"):
    """every coefficient of a B / Q / dict of them: path -> (kind, a, c); lower-bound objects (Q.lo) have kind lo"""
    if isinstance(o, E.B):
        for r in o.t:
            for key, (a, c) in o.t[r].items():
                out[f"{path}|{r}|{key}"] = (kind, a, c)
    elif isinstance(o, E.Q):
        walk(o.v, path + ".v", out, kind)
        if o.d is not None:
            walk(o.d, path + ".d", out, kind)
        if o.d2 is not None:
            walk(o.d2, path + ".d2", out, kind)
        if o.lo is not None:
            walk(o.lo, path + ".lo", out, "lo")
    elif isinstance(o, dict):
        for kk, v in o.items():
            walk(v, path + "/" + str(kk), out, kind)
    else:
        raise TypeError(f"unexpected {type(o)} at {path}")


def clone(o, path, flat):
    """a copy of o with every coefficient replaced by flat[path-of-it]; the key sets must agree"""
    if isinstance(o, E.B):
        nb = E.B()
        for r in o.t:
            for key, (a, c) in o.t[r].items():
                kind, a2, c2 = flat[f"{path}|{r}|{key}"]
                if a2 != a:
                    raise ValueError(f"exponent of X differs at {path}")
                nb.t[r][key] = (a, t2a(c2))
        return nb
    if isinstance(o, E.Q):
        q = E.Q(clone(o.v, path + ".v", flat),
                None if o.d is None else clone(o.d, path + ".d", flat),
                None if o.d2 is None else clone(o.d2, path + ".d2", flat),
                None if o.lo is None else clone(o.lo, path + ".lo", flat))
        return q
    if isinstance(o, dict):
        return {kk: clone(v, path + "/" + str(kk), flat) for kk, v in o.items()}
    raise TypeError(type(o))


def inputs_at(L0, point_values=True):
    """geometry, the numbers of known_lc, the kernel scalars; L0 a decimal string or an arb ball"""
    g = LC.GeoLC(K_ORD, L0, atoms=atoms(), outer=OUTER, gamma0=GAMMA0)
    k = LC.known_lc(g)
    kc = LC.kernel_lc(g, k)
    return g, k, kc


def flat_of(k, kc):
    f = {}
    walk(k, "k", f)
    return ({p: (kd, a, a2t(c)) for p, (kd, a, c) in f.items()}, {n: a2t(v) for n, v in kc.items()})


def sub_eval(args):
    """worker: the exact numbers of one sub-interval; mode ball (n a ball covering [a, b]) or right (mutation: the point b)"""
    a, b, mode = args
    ctx.prec = L3.AT.BF.PREC
    if mode == "ball":
        L0 = arb(a).union(arb(b))
    else:
        L0 = b
    g, k, kc = inputs_at(L0)
    return flat_of(k, kc)


def to_json(fl):
    fk, fc = fl
    return {"k": {p: [kd, a, str(t[0]), t[1]] for p, (kd, a, t) in fk.items()}, "kc": {n: [str(t[0]), t[1]] for n, t in fc.items()}}


def from_json(d):
    return ({p: (v[0], v[1], (int(v[2]), v[3])) for p, v in d["k"].items()}, {n: (int(v[0]), v[1]) for n, v in d["kc"].items()})


def worst(fls):
    """termwise worst case over a list of flats: max of upper-type, min of lower-type coefficients"""
    fk0, fc0 = fls[0]
    wk = dict(fk0)
    wc = dict(fc0)
    for fk, fc in fls[1:]:
        if set(fk) != set(wk):
            raise ValueError("the sub-intervals have different coefficient keys")
        for p, (kd, a, t) in fk.items():
            kd0, a0, t0 = wk[p]
            if a != a0:
                raise ValueError(f"exponent of X differs at {p}")
            x, y = t2a(t), t2a(t0)
            if (kd == "up" and x > y) or (kd == "lo" and x < y):
                wk[p] = (kd, a, t)
        for n, t in fc.items():
            x, y = t2a(t), t2a(wc[n])
            if (n in KC_UP and x > y) or (n in KC_LO and x < y):
                wc[n] = t
    return wk, wc


def dominated(pt, wo, tol_rel=0):
    """the violations: a point's coefficient above (upper-type) or below (lower-type) the worst case wo"""
    bad = []
    fk, fc = pt
    wk, wc = wo
    for p, (kd, a, t) in fk.items():
        x, y = t2a(t), t2a(wk[p][2])
        if (kd == "up" and x > y) or (kd == "lo" and x < y):
            bad.append((p, float(x), float(y)))
    for n, t in fc.items():
        x, y = t2a(t), t2a(wc[n])
        if (n in KC_UP and x > y) or (n in KC_LO and x < y):
            bad.append((n, float(x), float(y)))
    return bad


def hvals(scale=1):
    h = {s: {} for s in LC.COMPS}
    for key, v in H15.items():
        x = arb(float(Decimal(v))) / scale
        if key == "Sp":
            h["Sp"] = x
        else:
            c, r = key.split(".")
            h[c][r] = x
    return h


def lip_group(L_left, wo, h, mutate_theta=False):
    """closure and Lipschitz matrix with the worst-case inputs wo at the point L_left; returns the record"""
    g = LC.GeoLC(K_ORD, L_left, atoms=atoms(), outer=OUTER, gamma0=GAMMA0)
    kt = LC.known_lc(g)
    ftmp = {}
    walk(kt, "k", ftmp)
    wk, wc = wo
    # worst case must lie on the right side of the point at the left end
    pt = flat_of(kt, LC.kernel_lc(g, kt))
    bad = dominated(pt, wo)
    k = clone(kt, "k", wk)
    kc = {n: t2a(t) for n, t in wc.items()}
    rec = dict(left=L_left, left_not_dominated=len(bad))
    t0 = time.time()
    P, dg = LC.improve_lc(g, k, kc, h)
    fP, fh = LC.flat(P), LC.flat(h)
    ratio = max(float(fP[s] / fh[s]) for s in fh if fh[s] > 0)
    rec.update(closure_ratio=ratio, closes=bool(all(fP[s] < fh[s] for s in fh)), d0=float(dg["d0"]), NL=float(kc["NL"]))
    if not rec["closes"]:
        rec.update(theta=None, contraction=False)
        return rec
    rows, cols, Mx, hp = LC.lipschitz(g, k, kc, h, eta="1e-6", verbose=False, floor=LC.LIP_FLOOR)
    if mutate_theta:
        Mx = {c: {r: v * arb("1.7") for r, v in col.items()} for c, col in Mx.items()}
    lam, theta, v = LC.contraction_check(rows, cols, Mx)
    fl = LC.lip_floor(LC.LIP_FLOOR)
    rec.update(perron=lam, theta=float(theta.upper()), contraction=bool(theta < 1),
               floored=sum(1 for c in cols for r in rows if not Mx[c][r] > fl), time=round(time.time() - t0, 1))
    return rec


# ------------------------------------------------------------------------------------------------------------ commands
def cmd_factors():
    pts = ["15", "15.5", "20", "45", "100", "200", "1000"]
    base = None
    print("n-dependent inputs of the bound algebra, point values; k = coefficients of known_lc, kc = kernel scalars")
    first = None
    ok = True
    for L in pts:
        g, k, kc = inputs_at(L)
        fl = flat_of(k, kc)
        if first is None:
            first = (fl, g, kc)
            print(f"  ln n = {L}: {len(fl[0])} coefficients in k")
            continue
        bad = dominated(fl, first[0])
        nsame = sum(1 for p in fl[0] if fl[0][p][2] == first[0][0][p][2]) if False else 0
        print(f"  ln n = {L:>5}: coefficient violations against ln n = 15: {len(bad)}; "
              + "  ".join(f"{a} {float(first[2][a]):.4g}->{float(kc[a]):.4g}" for a in KC_UP + KC_LO if a != "c1")
              + f"; rho_max {float(first[1].rho_max):.3g}->{float(g.rho_max):.3g}")
        ok &= not bad
    print("every coefficient and scalar moves the way the table says: " + str(ok))
    return 0 if ok else 1


def cmd_repro():
    out = {}
    for L in ("15", "20"):
        t0 = time.time()
        ok, h, Ph, k, kc, rec, g = L3.closure_at(3, K_ORD, L, BOX, GAMMA0, atoms())
        rows, cols, Mx, hp = LC.lipschitz(g, k, kc, h, eta="1e-6", verbose=False, floor=LC.LIP_FLOOR)
        lam, theta, v = LC.contraction_check(rows, cols, Mx)
        out[L] = float(theta.upper())
        print(f"ln n = {L}: closes {ok}, Perron {lam:.4f}, certified theta {out[L]:.4f}  ({time.time() - t0:.0f} s)", flush=True)
    good = abs(out["15"] - 0.6701) < 5e-4 and abs(out["20"] - 0.1945) < 5e-4
    print("reproduces theta 0.670 at 15 and 0.1945 at 20: " + str(good))
    return 0 if good else 1


def get_flats(procs, cache, only=None):
    bp = breakpoints()
    subs = [(str(a), str(b)) for a, b in zip(bp[:-1], bp[1:])]
    if MUT == "gap":
        subs.pop(37)
    mode = "right" if MUT == "no_interval" else "ball"
    # cover check: contiguous, from 15 to 201
    cover_ok = Decimal(subs[0][0]) == 15 and Decimal(subs[-1][1]) == 201 and all(Decimal(subs[i][1]) == Decimal(subs[i + 1][0]) for i in range(len(subs) - 1))
    if not cover_ok:
        gaps = [(subs[i][1], subs[i + 1][0]) for i in range(len(subs) - 1) if Decimal(subs[i][1]) != Decimal(subs[i + 1][0])]
        print(f"COVER FAILS: gap(s) {gaps}")
        return None
    print(f"cover: {len(subs)} sub-intervals, contiguous from ln n = 15 to 201", flush=True)
    need = [s for s in subs if only is None or any(Decimal(g0) <= Decimal(s[0]) and Decimal(s[1]) <= Decimal(g1) for g0, g1 in only)]
    todo, res = [], {}
    for s in need:
        fn = os.path.join(cache, f"sub_{mode}_{s[0]}_{s[1]}.json") if cache else None
        if fn and os.path.exists(fn):
            res[s] = from_json(json.load(open(fn)))
        else:
            todo.append((s, fn))
    if todo:
        t0 = time.time()
        if procs > 1:
            import multiprocessing as mp
            with mp.get_context("spawn").Pool(procs) as pool:
                outs = pool.map(sub_eval, [(s[0], s[1], mode) for s, _ in todo], chunksize=4)
        else:
            outs = [sub_eval((s[0], s[1], mode)) for s, _ in todo]
        for (s, fn), fl in zip(todo, outs):
            res[s] = fl
            if fn:
                json.dump(to_json(fl), open(fn, "w"))
        print(f"  {len(todo)} sub-intervals evaluated in {time.time() - t0:.0f} s", flush=True)
    return res


def cmd_intervals(tail=False):
    procs = int(OPTS.get("procs", "3"))
    cache = OPTS.get("cache")
    if cache:
        os.makedirs(cache, exist_ok=True)
    gsel = [int(i) for i in OPTS["groups"].split(",")] if "groups" in OPTS else list(range(len(GROUPS)))
    only = [GROUPS[i] for i in gsel]
    res = get_flats(procs, cache, only)
    if res is None:
        return 1
    h = hvals(3 if MUT == "h_low" else 1)
    allok = True
    records = []
    print("group of ln n        theta   Perron  closure P/h  d0         floored  excess of worst case over the left end's point values", flush=True)
    for gi in gsel:
        g0, g1 = GROUPS[gi]
        fls = [res[s] for s in sorted(res, key=lambda s: Decimal(s[0])) if Decimal(g0) <= Decimal(s[0]) and Decimal(s[1]) <= Decimal(g1)]
        if not fls:
            print(f"  [{g0}, {g1}]: no sub-interval in the cover")
            allok = False
            continue
        wo = worst(fls)
        if MUT == "wrong_dir":
            # a lower-type scalar from the upper end of the ball: the largest N_L over the sub-intervals
            wc = dict(wo[1])
            wc["NL"] = max((fc["NL"] for fk, fc in fls), key=t2a)
            wo = (wo[0], wc)
        # dominance: interior points against the worst case of the group
        lo_, hi_ = Fraction(Decimal(g0)), Fraction(Decimal(g1))
        samples = sorted({str(Decimal(float(lo_ + (hi_ - lo_) * Fraction(i, 8))).quantize(Decimal("0.0001"))) for i in (0, 1, 3, 4, 6, 8)})
        nbad = 0
        for L in samples:
            g, k, kc = inputs_at(L)
            nbad += len(dominated(flat_of(k, kc), wo))
        if nbad:
            print(f"  [{g0}, {g1}]: DOMINANCE FAILS at {nbad} coefficients of interior points {samples}")
            allok = False
            continue
        try:
            rec = lip_group(g0, wo, h, mutate_theta=(MUT == "theta15" and gi == 0))
        except ValueError as ex:
            print(f"  [{g0}, {g1}]: FAILS: {ex}")
            allok = False
            continue
        gl = LC.GeoLC(K_ORD, g0, atoms=atoms(), outer=OUTER, gamma0=GAMMA0)
        kl = LC.known_lc(gl)
        kcl = LC.kernel_lc(gl, kl)
        exc = {a: float(t2a(wo[1][a]) / kcl[a]) - 1 for a in ("gF", "gNa", "NL")}
        rec.update(group=[g0, g1], excess=exc, samples=samples)
        records.append(rec)
        th = rec.get("theta")
        ths = "none" if th is None else format(th, ".4f")
        print(f"  [{g0:>5}, {g1:>5}]  {ths:>7}  {rec.get('perron', float('nan')):.4f}  "
              f"{rec['closure_ratio']:.4f}  {rec['d0']:.4g}  {rec.get('floored', '-')}  "
              + " ".join(f"{a} {v:+.2e}" for a, v in exc.items()), flush=True)
        allok &= bool(rec["closes"] and rec["contraction"] and rec["left_not_dominated"] == 0)
    if OPTS.get("out"):
        json.dump(records, open(OPTS["out"], "w"), indent=1)
    print("every group closes (P(h) < h) with theta < 1, the cover has no gap and the interior points are dominated: " + str(allok))
    return 0 if allok else 1


def cmd_tail():
    cache = OPTS.get("cache")
    res = get_flats(1, cache, only=[GROUPS[-1]])
    if res is None:
        return 1
    fls = [res[s] for s in res]
    wo = worst(fls)
    ok = True
    for L in ("300", "500", "1000", "10000", "100000", "1000000"):
        g, k, kc = inputs_at(L)
        bad = dominated(flat_of(k, kc), wo)
        print(f"  ln n = {L:>8}: violations against the tail seed's worst case: {len(bad)}"
              + (f"  e.g. {bad[0]}" if bad else ""))
        ok &= not bad
    print("the tail points are dominated by the worst case of [200, 201]: " + str(ok))
    return 0 if ok else 1


def cmd_csv():
    import csv
    recs = []
    for fn in POS[2:]:
        recs += json.load(open(fn))
    recs.sort(key=lambda r: float(r["group"][0]))
    with open(POS[1], "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["ln_n_from", "ln_n_to", "theta", "perron", "closure_ratio", "d0", "floored", "excess_gF", "excess_gNa", "excess_NL"])
        for r in recs:
            w.writerow([r["group"][0], r["group"][1], f"{r['theta']:.6g}", f"{r['perron']:.6g}", f"{r['closure_ratio']:.6g}",
                        f"{r['d0']:.6g}", r["floored"]] + [f"{r['excess'][a]:.3g}" for a in ("gF", "gNa", "NL")])
    print(f"{len(recs)} rows written to {POS[1]}")
    return 0


def main():
    if MUT == "sign_exp":
        orig = E.term_sup

        def flipped(r, key, a, c):
            return orig(r, (key[0], -key[1]), a, c)
        E.term_sup = flipped
    cmd = POS[0] if POS else ""
    ctx.prec = L3.AT.BF.PREC
    if cmd == "repro":
        return cmd_repro()
    if cmd == "factors":
        return cmd_factors()
    if cmd == "intervals":
        try:
            return cmd_intervals()
        except ValueError as ex:
            print(f"FAILS: {ex}")
            return 1
    if cmd == "tail":
        return cmd_tail()
    if cmd == "csv":
        return cmd_csv()
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
