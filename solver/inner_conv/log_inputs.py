"""What --exact of log_chain.py rests on (notes/LOW_D_MATH.md).

    log_inputs.py tables STATE.npz [--mutate=entry|cache] [--weakest=1e-46]
                                                       every array of the quad-double grid, made after the double-double one as in a solve, against the same made with 110 digits:
                                                       the largest relative error over the weakest singular value has to stay below 1e-12.  And at M 9 the residual against
                                                       the same formulas in 75-digit mpmath numbers.  cache: Chebyshev tables made by the double-double grid with 50 digits
    log_inputs.py plant STATE.npz                      how far an error of 2^-113 in each input moves the period, to first order, with the tangent at STATE
    log_inputs.py solver STATE.npz [--mutate=blind|double]
                                                       the solver must give back z from (tangent) z within 1e-3, for the weakest direction, a smooth change and a random z.
                                                       Both controls pass the sweeps' own test and must fail here: a solver that does not see the weakest direction, and one
                                                       with the small system's columns in double-double but for the weakest (at a start of solution 10 with M 89 and points 3x44+68)
    log_inputs.py tails STATE.npz... [--brief] [--runs=RUN.jsonl,...] [--out=FILE.jsonl]
                                                       Chebyshev coefficients of the fields in each piece, at a quarter, half, three quarters and the end of the degrees, for the ten
                                                       lowest, middle and top harmonic parts.  What is left at the end in the cone's piece has to be far below the weakest
                                                       singular value; --runs gives that value from the record of the solve, and --out keeps the three numbers.  A warning,
                                                       not an error estimate.  Without a state: planted coefficients, of which --mutate=one
                                                       spoils one value of the function by 1e-30 and must fail
    log_inputs.py step STATE.npz... [--out=FILE.jsonl] one Newton step from each state with a new tangent and new factors, then more with the same factors: the period before and
                                                       after, the residual and its floor
    log_inputs.py back STATE.npz --off=1e-5 [--keep=1e-29] [--tol=1e-11, 1e-14 with --save] [--save]
                                                       Newton's iteration from STATE with its fields and its period changed by that factor, and the
                                                       test of `solver` on the factors it made; --save puts the state it
                                                       comes back to, all four parts, over STATE

solver and back add what they find to the POINT record of that state with --points=FILE.jsonl: returns (the largest of the three errors), at_cuts (what
the state leaves in the equations of the two characteristics that are not asked for at the cuts: truncation), back_off, back_error, residual (after Newton's last step) and
floor (what rounding leaves of it).
"""
import functools, json, os, re, sys, time

import mpmath as mp
import numpy as np

import log_chain as ch
import log_colloc as lc

EPS = 2.0 ** -113


class Digits:
    """mpmath, but where the solver asks for 75 digits it gets more"""
    def __init__(s, n): s.mp = Digits.Context(n)
    def __getattr__(s, k): return getattr(mp, k)

    class Context:
        def __init__(s, n): s.n = n
        def __getattr__(s, k): return getattr(mp.mp, k)
        def __setattr__(s, k, v): s.__dict__.__setitem__(k, v) if k == "n" else setattr(mp.mp, k, s.n if k == "dps" and v == 75 else v)


class MP:
    """an array of mpmath numbers with the interface of lc.QD"""
    __array_priority__ = 102

    def __init__(s, v): s.v = np.array(v, dtype=object) if not isinstance(v, np.ndarray) else v if v.dtype == object else np.vectorize(mp.mpf, otypes=[object])(v)
    h, p = property(lambda s: s.v.astype(float)), property(lambda s: [s.v])
    shape, T = property(lambda s: s.v.shape), property(lambda s: MP(s.v.T))
    def _op(f): return lambda a, b: MP(f(a.v, wide(b).v))
    __add__ = __radd__ = _op(np.add); __mul__ = __rmul__ = _op(np.multiply); __sub__ = _op(np.subtract); __truediv__ = _op(np.divide); __matmul__ = _op(np.dot)
    __rsub__, __rtruediv__ = _op(lambda a, b: b - a), _op(lambda a, b: b / a)
    def __neg__(s): return MP(-s.v)
    def __getitem__(s, i): return MP(s.v[i])
    def __setitem__(s, i, v): s.v[i] = wide(v).v
    def reshape(s, *n): return MP(s.v.reshape(*n))


def wide(v):
    if isinstance(v, MP): return v
    if isinstance(v, (lc.DD, lc.QD)): return MP(sum((MP(q).v for q in v.p[1:]), MP(v.p[0]).v))
    return MP(np.asarray(v))


def system(path):
    """the stored state on its grid in double-double and in quad-double"""
    s, x = lc.load(path, ch.Pieces); s.join(x); q = again(s); f = np.load(path); return s, q, lc.QD(f["h"], f["l"], *(f["rest"] if "rest" in f else ()))


def again(s, num=lc.qd, **new):
    a = dict(D=s.D, uend=s.uend, u0=s.u0, cut=s.cut); a.update(new); q = ch.Pieces(a["D"], s.M, s.degrees, a["uend"], a["u0"], s.bend, cut=a["cut"], num=num); q.bends(s.gam); q.k = [lc.quad(k) for k in s.k]; return q


def tables(q):
    """every quad-double array that the grid holds, by name"""
    return {**{k: v for k, v in sorted(vars(q).items()) if isinstance(v, lc.QD)}, **{f"piece {i} coefficients": v for i, v in enumerate(q.A)}, **{f"piece {i} {k}": p[j] for i, p in enumerate(q.loc) for j, k in ((2, "U d/dU"), (3, "d/dU"), (4, "integral"))}}


def check_tables(path, mutate, weakest):
    """the grids are made in the order of a solve, the double-double one first, and what one keeps for the next is thrown away before the reference is made"""
    real = lc.cheb; real.cache_clear()
    if mutate == "cache": lc.cheb = functools.cache(lc.cheb_tables)
    s, q, x = system(path); lc.cheb = real; real.cache_clear(); lc.mp = Digits(110); r = again(s); lc.mp = mp; real.cache_clear(); ch.Pieces.mutate2 = None; worst = {}
    if mutate == "entry": bump(q.loc[-1][2], (3, 4))
    for (k, a), b in zip(tables(q).items(), tables(r).values()): worst[k.split(" ", 2)[-1] if k[:5] == "piece" else k] = max(worst.get(k.split(" ", 2)[-1] if k[:5] == "piece" else k, 0), (a - b).max() / b.max())
    e = max(worst.values()); ok = e < 1e-12 * weakest; print(f"{'ok  ' if ok else 'FAIL'} tables against 110 digits, largest difference over largest entry {e:.1e}; over a weakest singular value of {weakest:.0e} that is {e / weakest:.1e} in the state, bound 1e-12: " + ", ".join(f"{k} {v:.0e}" for k, v in worst.items()))
    a = s.D, 9, s.degrees, s.uend, s.u0, s.bend; t = ch.Pieces(*a, cut=s.cut); y = lc.start(t, path); t.join(y); q = again(t); f = q.res(lc.quad(y)); keep = lc.quad, lc.low, lc.exp, lc.ln, lc.QD
    if mutate == "entry": bump(q.loc[-1][2], (3, 4)); f = q.res(lc.quad(y))
    elem = lambda g: lambda a: MP(np.vectorize(g, otypes=[object])(a.v)); lc.quad = wide; lc.exp, lc.ln = elem(mp.exp), elem(mp.log); lc.QD = MP
    def low(v): return v if not isinstance(v, MP) else lc.DD(*(np.reshape(p, v.shape) for p in __import__("multidouble").dd_from_mp(list(v.v.ravel()))))
    lc.low = ch.low = low
    try: m = ch.Pieces(*a, num=MP, cut=s.cut); m.arr = MP; m.bends(t.gam); m.k = [wide(k) for k in t.k]; mp.mp.dps = 75; g = m.res(wide(y))
    finally: lc.quad, lc.low, lc.exp, lc.ln, lc.QD = keep; ch.low = keep[1]
    d = float(abs((wide(f) - g).v).max()); size = max(np.abs(p[2].h).sum(1).max() for p in q.loc); two = d < size * 2e-63                    # 2^-209, eight units in the last place of what is summed
    print(f"{'ok  ' if two else 'FAIL'} residual at M 9, points {s.degrees}, against 75-digit numbers: largest difference {d:.1e}, bound {size * 2e-63:.1e}, a row of U d/dU sums to {size:.0e}"); return ok and two


def bump(a, i): a.p[2][i] += a.p[0][i] * EPS


def more(text): mp.mp.dps = 75; return mp.nstr(mp.mpf(text) * (1 + mp.mpf(EPS)), 60)


def factor(s, q, x):
    t = time.time(); J = s.res(lc.low(x), True)[1]; f, Jq = q.res(x, True); F = s.factors(J, 2 * s.K + 30, Jq); print(f"  {F.info}  {time.time() - t:.0f} s", flush=True); return F, f, Jq


def plant(path):
    s, q, X = system(path); x = X; F, f, Jq = factor(s, q, x); w = x.h[-1]; o, k = q.loc[-1][:2]; i = o + k // 2

    def one(name, r):
        g = -(r.res(X) - f)
        if not np.abs(g.h[:s.nf]).any(): g[:1] = g.max() * 1e-60                                                                        # `refine` cannot take a right side of zeros
        d = F.solve(g); print(f"{name:58s} state {d.max():.1e}  period {-2 * np.pi / w ** 2 * d.h[-1]:+.1e}", flush=True)
    def spoil(name, change): r = again(s); change(r); one(name, r)
    spoil("one entry of U d/dU at the cone", lambda r: bump(r.loc[-1][2], (k // 2, k // 3)))
    spoil("one entry of the integral at the cone", lambda r: bump(r.loc[-1][4], (k // 2, k // 3)))
    spoil("one entry of U d/dU at the center", lambda r: bump(r.loc[0][2], (9, 7)))
    spoil("one point's u, the derivatives not", lambda r: bump(r.u, i))
    spoil("beta at one point", lambda r: (bump(r.beta, i), r.bends(s.gam)))
    spoil("U beta' at one point", lambda r: (bump(r.dbeta, i), r.bends(s.gam)))
    spoil("one value of a cosine, on one line", lambda r: bump(r.B, (3, 2)))
    spoil("one entry of the projection on harmonics", lambda r: bump(r.P, (2, 3)))
    spoil("one weight of the value at U = 1", lambda r: bump(r.at1, (0, i)))
    spoil("1/(D - 2), everywhere", lambda r: bump(r.e, 0))
    spoil("1/(D - 3), everywhere", lambda r: bump(r.e1, 0))
    one("D", again(s, D=more(s.D))); one("u0", again(s, u0=more(s.u0))); one("uend", again(s, uend=more(s.uend))); one("the cut", again(s, cut=more(s.cut)))
    def bend(r): g = lc.quad(s.gam[:, None]) * (1 + lc.quad(np.random.default_rng(3).normal(size=(s.L, 1))) * EPS); ga, r.gt = r.C @ g, r.Ct @ g; r.a1, r.b1 = r.beta + r.beta2 * ga, r.dbeta + r.dbeta2 * ga
    spoil("the bend of the lines, every harmonic", bend)
    spoil("the mix of the two equations at a cut, every entry", lambda r: setattr(r, "k", [v * (1 + lc.quad(np.random.default_rng(4).normal(size=v.shape)) * EPS) for v in r.k]))


def smooth(s, g):
    """a change of the fields that a coarse grid can hold: ten Chebyshev polynomials in s and harmonics that fall like 1/2^k"""
    t = np.arccos(np.clip(2 * np.log1p(s.u.h / float(s.u0)) / s.S - 1, -1, 1)); T = np.cos(np.arange(10)[:, None] * t); f = lambda: (g.normal(size=(2 * s.K, 10)) * 0.5 ** (np.arange(2 * s.K) // 2)[:, None] * 0.6 ** np.arange(10)) @ T
    y, z = f(), f(); y[1, 0] = 0; l = g.normal(size=s.L) * 0.5 ** ((np.arange(s.L) + 1) // 2); v = np.r_[y.ravel(), z.ravel(), l, g.normal()]; return lc.quad(v / np.abs(v).max())


def record(points, path, s, x, **more):
    """the POINT line of this D, M and layout with more in it"""
    lines = [json.loads(v) for v in open(points)] if os.path.exists(points) else []; mine = [r for r in lines if (float(r["D"]), r["M"], r["degrees"]) == (float(s.D), s.M, s.degrees)] or [dict(D=s.D, Delta=f"{s.period(x):.13f}", M=s.M, N=s.N, degrees=s.degrees, state=os.path.basename(path))]
    if mine[-1] not in lines: lines.append(mine[-1])
    mine[-1].update(more)
    with open(points + ".new", "w") as h: h.writelines(json.dumps(r) + "\n" for r in lines)
    os.replace(points + ".new", points)


def double():
    """the solver before e297dc4f2: only the weakest columns, and not the part of the solution without the small system, in quad-double"""
    ch.WEAK = 1e-5; real = ch.Elim.refine; ch.Elim.refine = lambda s, f, X, k, *J: None if k == 1 and J and J[0] is s.exact else real(s, f, X, k, *J)


def solver(path, mutate, points):
    if mutate == "double": double()
    s, q, x = system(path); F, f, Jq = factor(s, q, x); worst = planted(s, F, f, mutate)
    if points: record(points, path, s, x, returns=float(worst), at_cuts=f.max())
    return worst < 1e-3


def planted(s, F, f, mutate=None):
    """the largest error of three known vectors that the factors F give back; f is the residual where F was made"""
    Jq = F.exact; worst = 0; print(f"  the equations not solved for at the cuts leave {f.max():.1e}")
    g = np.random.default_rng(7); n = s.size + 1; v = lc.quad(g.normal(size=n)); weak = F.solve(v); least = v.max() / weak.max(); weak = weak * (1 / weak.max()); print(f"  the weakest direction: tangent times it is {(Jq @ weak[:, None]).max():.1e}, from a random right side {least:.0e}")
    if mutate == "double": print(f"  control: {ch.WEAK:.0e} of the largest singular value and below in quad-double")
    if mutate == "blind": real, e = F.once, weak.h / np.linalg.norm(weak.h); F.once = lambda r: (lambda y: y - lc.quad(e) * float(e @ y.h))(real(r))
    d = F.solve(-f); print(f"  Newton's step here {d.max():.2e}, dw {d.h[-1]:+.2e}, of the right side {f.max():.1e} it leaves {(f + (Jq @ d[:, None])[:, 0]).max():.1e}  {F.info[len(F.base) + 2:]}", flush=True)
    for name, z in ("the weakest direction", weak), ("a smooth change", smooth(s, g)), ("a random z", lc.quad(g.normal(size=n))):
        try: y = F.solve((Jq @ z[:, None])[:, 0]); d = (y - z).max() / z.max(); told = F.info[len(F.base) + 2:]
        except lc.Weak as e: d, told = np.inf, str(e)
        ok = d < 1e-3; worst = max(worst, d); print(f"{'ok  ' if ok else 'FAIL'} {name}: comes back within {d:.1e} ({told})", flush=True)
    return worst


def tails_check(mutate):
    k, c = 40, np.random.default_rng(3).normal(size=41) * 10.0 ** -np.arange(41); mp.mp.dps = 75; at = [mp.pi * j / k for j in range(k + 1)]; import multidouble as md
    f = lc.QD(*md.qd_from_mp([mp.fsum(mp.mpf(float(v)) * mp.cos(i * t) for i, v in enumerate(c)) for t in at])).reshape(1, k + 1); f[:, -1:] = f[:, -1:] + f[:, -1:] * (1e-30 * (mutate == "one")); got, want = lc.ends(f, k), np.abs(c[-3:]).max(); ok = abs(got / want - 1) < 1e-12
    print(f"{'ok  ' if ok else 'FAIL'} planted coefficients: the largest of the last three is {got:.12e}, put in {want:.12e}"); return ok


def tails(paths, runs, out, brief):
    import multidouble as md
    mp.mp.dps = 75; made = {r["state"]: r for f in runs for r in map(json.loads, open(f)) if "state" in r}
    for path in paths:
        s, q, x = (*lc.load(path, ch.Pieces), None) if brief else system(path); f = np.load(path); full = "rest" in f; x = lc.QD(f["h"], f["l"], *(f["rest"] if full else ())); a = lc.QD(*(v[:s.nf].reshape(2, 2 * s.K, s.N + 1) for v in x.p)); ends = slice(0, 10), slice(s.K - 5, s.K + 5), slice(2 * s.K - 10, 2 * s.K)
        print(f"{os.path.basename(path)}: {'four' if full else 'two'} parts" + ("" if brief else f", the equations not asked for at the cuts leave {q.res(x).max():.1e}"))
        for i, (o, k, *_) in enumerate(() if brief else q.loc):
            half = lambda j: mp.mpf(1) / (1 + (j in (0, k))); T = md.qd_from_mp([2 * half(i) * half(j) * mp.cos(mp.pi * i * j / k) / k for i in range(k + 1) for j in range(k + 1)])
            c = np.abs((a[:, :, o:o + k + 1].reshape(-1, k + 1) @ lc.QD(*(np.reshape(v, (k + 1, k + 1)) for v in T)).T).h).reshape(2, 2 * s.K, k + 1); at = [int(f * (k + 1)) for f in (0.25, 0.5, 0.75, 1)]
            print(f"  piece {i}, {k + 1} points: " + "   ".join(name + " " + " ".join(f"{c[:, h, m - 3:m].max():.0e}" for m in at) for name, h in zip(("low", "middle", "top"), ends)), flush=True)
        r = made.get(os.path.basename(path), {}); told = re.search(r"smallest singular value about ([\d.e+-]+)", r.get("info", "")); s.weakest = r.get("weakest") or (float(told[1]) if told else None); v = lc.ratio(s, x)
        if not full: v.update(cone_tail=None, tail_ratio=None); print("  a state stored in double-double: its last coefficients are rounding, `step` makes them anew"); continue
        print(f"  at the cone the last coefficients are {v['cone_tail']:.1e}, the weakest singular value {v['weakest'] or float('nan'):.0e}, the ratio {v['tail_ratio'] or float('nan'):.1e}", flush=True)
        if out: print(json.dumps(dict(state=os.path.basename(path), D=s.D, M=s.M, degrees=s.degrees, Delta=f"{s.period(x):.13f}", **v)), file=open(out, "a"), flush=True)


def step(paths, out):
    for path in paths:
        t = time.time(); s, q, x = system(path); F, f, Jq = factor(s, q, x); s.weakest = F.least; a = s.period(x); r0, n = f.max(), []
        for _ in range(5):
            d = F.solve(-f); x = x + d; f = q.res(x); n.append((s.period(x), d.max()))
            if d.max() < 1e-14 or not d.max() < 0.01: break
        r = dict(state=os.path.basename(path), D=s.D, M=s.M, N=s.N, degrees=s.degrees, before=f"{a:.13f}", after=f"{n[0][0]:.13f}", change=n[0][0] - a, steps=[v[1] for v in n], last=f"{n[-1][0]:.13f}", change_last=n[-1][0] - a, residual_before=r0, residual=f.max(), floor=q.floor(x), **lc.ratio(s, x), seconds=round(time.time() - t))
        print(f"D {s.D} M {s.M} {s.degrees}: {a:.13f}, one step {n[0][1]:.1e} -> {n[0][0]:.13f} ({r['change']:+.1e}), {len(n)} steps {n[-1][1]:.0e} -> {n[-1][0]:.13f} ({r['change_last']:+.1e}), residual {r0:.0e} -> {f.max():.1e}, floor {r['floor']:.0e}, last coefficients at the cone {r['cone_tail']:.1e}, weakest value {r['weakest']:.0e}, ratio {r['tail_ratio']:.1e}, {r['seconds']} s", flush=True)
        if out: print(json.dumps(r), file=open(out, "a"), flush=True)


def back(path, off, keep, save, points, tol=1e-11):
    s, q, x = system(path); nf = s.nf; X = lc.QD(*(v.copy() for v in x.p)); X[:nf] = x[:nf] * (1 + off); X[-1:] = x[-1:] * (1 + off); q.keep = keep; r = s.newton(X, 20, tol, fine=q, exact=True); a, b = s.period(x), s.period(r); ok = abs(a - b) < 1e-9 and s.step < 1e-9
    print(f"{'ok  ' if ok else 'FAIL'} D {s.D} M {s.M} {s.degrees}: from {s.period(X) - a:+.1e} off back to {b:.13f}, {b - a:+.1e} from the stored {a:.13f}, last step {s.step:.0e}, residual {s.end[0]:.1e}, floor {s.end[1]:.1e}")
    worst = planted(s, s.used, q.res(s.whole)); ok &= worst < 1e-3
    if points: record(points, path, s, x, back_off=s.period(X) - a, back_error=b - a, last_step=float(s.step), residual=s.end[0], floor=s.end[1], returns=float(worst), **lc.ratio(s, s.whole))
    if save and ok: s.save(path, r)
    return ok


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if a[:1] == ["tables"]: sys.exit(not check_tables(a[1], kw.get("mutate"), float(kw.get("weakest", 1e-46))))
    if a[:1] == ["plant"]: sys.exit(plant(a[1]))
    if a[:1] == ["solver"]: sys.exit(not solver(a[1], kw.get("mutate"), kw.get("points")))
    if a[:1] == ["tails"]: sys.exit(tails(a[1:], kw["runs"].split(",") if "runs" in kw else (), kw.get("out"), "brief" in kw) if a[1:] else not tails_check(kw.get("mutate")))
    if a[:1] == ["step"]: sys.exit(step(a[1:], kw.get("out")))
    if a[:1] == ["back"]: sys.exit(not back(a[1], float(kw.get("off", 1e-5)), float(kw.get("keep", 1e-29)), "save" in kw, kw.get("points"), float(kw.get("tol", 1e-14 if "save" in kw else 1e-11))))
    sys.exit(__doc__)
