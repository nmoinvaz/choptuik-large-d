#!/usr/bin/env python3
"""second_branch.py: what solution 1's period series in e = 1/(D - 2) meets at its square-root point, and the other branch there (#1326).

The coefficients X_j of the fields come from large_d_series.run (exact orders at D = infinity); the finite-e fields are polished with conv_v.ConvV, which takes any e.

    second_branch.py series STATE OUT.npz [--M= --J= --a= --K= --prec= --every=10]   large_d_series.run with the fields of every order stored (npz, float64)
    second_branch.py trace SER.npz --M= --J= --a= --e0= --nt= --every= --out=PREFIX --e_end=   branch 1 into the fold and out along branch 2: PREFIX.npz, .log
    second_branch.py scan TRACE.npz --M= --J= --a= --k= --csv= --samples=              omega either side of e_k and the pole fits (planted pole in the data)
    second_branch.py series_poles SERIES.json [--lo= --hi= --p= --csv=]                the series' pole strength r_k at each k of KS
    second_branch.py resonance TRACE.npz --k=10,11,12 --csv=OUT.csv                    E_k and omega across e_k (E_k times the distance is the residue)
    second_branch.py onset SERIES.json --poles=series_poles.csv [--csv=]          the order at which a pole of the fit's bound would outgrow w_j
    second_branch.py compare SER.npz --es=E,E --csv= [--M= --J= --nt= --it=]           series fields polished by Newton, omega against the series and the fractions
    second_branch.py branch2 TRACE.npz --out= [--at= --M= --J=]                        branch 2 at another truncation
    second_branch.py refine TRACE.npz --at=ROWS --csv= [--cfg=]                        stored states re-solved at other (M, J)
    second_branch.py tables --poles= --step1= --resolution= --series= --resonance= --trace=   the tracked tables of data/
    second_branch.py check_pole | check_series | check_step1 | check_resonance | controls  checks, each with a --mutate= that must exit 1 (see notes/SECOND_BRANCH.md 6)
Needs python-flint and mpmath for the series and the tables. No extended precision (np.longdouble) is used.
"""
import csv, json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
from scipy.linalg import lu_factor, lu_solve
from conv_v import ConvV, revar

KW = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--") and "=" in v); ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]


def fields_of(s):
    """(order, Y|Z, power, harmonic, re|im) float64 and the w_j, from the orders of a finished or running large_d_series Solve"""
    q = s.q; X = [np.array([[[float(x) for x in q.cf(p)] for p in pair] for h in o[:2] for pair in h]).reshape(2, q.K, 2, q.N).transpose(0, 3, 1, 2) for o in s.X0]
    return np.array(X), np.array([float(o[2]) for o in s.X0])


def series(path, out):
    import large_d_series as L
    keep = []; every = int(KW.get("every", 10)); dump = L.json.dump
    init = L.Solve.__init__
    L.Solve.__init__ = lambda self, q: (init(self, q), keep.append(self))[0]
    def save(res, h):
        dump(res, h)
        if keep and len(keep[0].X0) % every == 0 and keep[0].X0: X, w = fields_of(keep[0]); np.savez(out, X=X, w=w, M=int(KW["M"]), J=int(KW["J"]), a=float(KW["a"]))
    L.json = type("J", (), {"dump": staticmethod(save)})
    s = L.run(path, out.replace(".npz", ".json")); X, w = fields_of(s); np.savez(out, X=X, w=w, M=s.q.M, J=s.q.J, a=float(s.q.a))


def load(path):
    d = np.load(path); return d["X"], d["w"], int(d["M"]), int(d["J"]), float(d["a"])


def start(c, X, w, e, nt=None):
    """the orders X_j summed at e, as a state of ConvV c (same a; powers and harmonics cut to c's), phase turned so that Re Y_(0,1) = 0"""
    nt = nt or len(w); P = sum(X[j][:, :c.J + 1, :c.K] * e ** j for j in range(nt)); Y = (P[..., 0] + 1j * P[..., 1]) * (1j) ** np.arange(1, 2 * c.K, 2)
    return c.pack(Y[0], Y[1], sum(w[j] * e ** j for j in range(nt)))


class Lu:
    """LU of a matrix after scaling its rows and then its columns to unit maximum: the Jacobian's raw condition number (1e11 to 1e16 at J = 60) is the size of its entries, not of the problem"""
    def __init__(s, A):
        s.r = 1 / np.abs(A).max(1); A = A * s.r[:, None]; s.c = 1 / np.abs(A).max(0); s.lu = lu_factor(A * s.c[None, :])

    def solve(s, b): return s.c * lu_solve(s.lu, b * s.r)


class Branch:
    """the state of ConvV (M, J, a) as a function of e: Newton at fixed e and pseudo-arclength continuation in (omega, e)"""
    ES, WS = 0.01, 1.0
    SX = 1e-2                                                       # the fields' own step: the combinations of tail coefficients that omega does not see stay at the noise of the residual (1e-5 at J = 60)

    def __init__(s, M, J, a, log=print):
        s.M, s.J, s.a, s.log, s.dbg = M, J, a, log, False; s.n = 4 * ((M + 1) // 2) * (J + 1) + 1; s.nj = 0

    cv = lambda s, e: ConvV(s.M, s.J, s.a, e)
    F = lambda s, x, e: s.cv(e).res(x)

    def FJ(s, x, e): s.nj += 1; return s.cv(e).res(x, True)

    def Fe(s, x, e):
        h = 1e-6 * max(abs(e), 0.01); return (s.F(x, e + h) - s.F(x, e - h)) / (2 * h)

    def newton(s, x, e, tol=1e-11, it=12):
        """Newton at fixed e, exact Jacobian each step; returns x, the last step in omega, the largest step in the fields, and the number of steps"""
        for k in range(it):
            f, Jm = s.FJ(x, e); d = Lu(Jm).solve(-f); x = x + d; sw = abs(d[-1]); sx = np.abs(d[:-1]).max() / max(1.0, np.abs(x[:-1]).max())
            if sw < tol and sx < s.SX: return x, sw, sx, k + 1
        return x, sw, sx, it

    def bordered(s, x, e, t):
        """the Jacobian of (F, t . dz) in z = (x, e): matrix of size n + 1"""
        f, Jm = s.FJ(x, e); n = s.n; B = np.zeros((n + 1, n + 1)); B[:n, :n] = Jm; B[:n, n] = s.Fe(x, e); B[n, n - 1], B[n, n] = t[n - 1] / s.WS ** 2, t[n] / s.ES ** 2
        return f, B

    def unit(s, t): return t / np.hypot(t[s.n - 1] / s.WS, t[s.n] / s.ES)

    def tangent(s, x, e, t_prev, lu=None):
        if lu is None: _, B = s.bordered(x, e, t_prev); lu = Lu(B)
        r = np.zeros(s.n + 1); r[s.n] = 1.0; t = lu.solve(r); return s.unit(t) * np.sign(t[s.n - 1] * t_prev[s.n - 1] / s.WS ** 2 + t[s.n] * t_prev[s.n] / s.ES ** 2)

    def corrector(s, x0, e0, t, ds, tol=1e-9, it=8):
        """z0 + ds t corrected onto the branch with t . (z - z0) = ds (in the metric of omega, e); chord iteration with the Jacobian of the predictor"""
        n = s.n; z = np.append(x0, e0) + ds * t; f, B = s.bordered(z[:n], z[n], t); lu = Lu(B); last = np.inf
        for k in range(it):
            g = t[n - 1] * (z[n - 1] - x0[n - 1]) / s.WS ** 2 + t[n] * (z[n] - e0) / s.ES ** 2 - ds; f = s.F(z[:n], z[n]); d = lu.solve(-np.append(f, g)); z = z + d
            sw = max(abs(d[n - 1]), abs(d[n]) * 1e-2); sx = np.abs(d[:n - 1]).max() / max(1.0, np.abs(z[:n - 1]).max())
            if s.dbg: s.log(f"    corrector {k}: |F| {np.abs(f).max():.1e}  g {g:+.1e}  step omega {d[n - 1]:+.1e} e {d[n]:+.1e} fields {np.abs(d[:n - 1]).max():.1e} at {np.abs(d[:n - 1]).argmax()}")
            if sw < tol and sx < s.SX: return z, k + 1, lu
            if k and sw > 0.5 * last and sw > 1e-8: return None, k + 1, lu
            last = sw
        return None, it, lu

    def march(s, x, e, t, stop, ds=0.2, dsmax=0.5, dsmin=1e-6, maxn=1000, rows=None, every=None):
        """follow the branch from (x, e) with unit tangent t until stop(e, omega, x) is true; rows collects (e, omega, x)"""
        rows = [] if rows is None else rows; lu = None; n = s.n; rows.append((e, x[-1], x.copy()))
        for step in range(maxn):
            while True:
                z, k, lu = s.corrector(x, e, t, ds)
                if z is not None: break
                ds /= 2
                if ds < dsmin: s.log(f"  step failed at e {e:.8f}, omega {x[-1]:.8f}"); return rows, x, e, t
            x1, e1 = z[:n], z[n]; t = s.tangent(x1, e1, t, lu); x, e = x1, e1; rows.append((e, x[-1], x.copy()))
            if every and step % every == 0: s.log(f"  e {e:+.8f}  omega {x[-1]:.10f}  ds {ds:.1e}  iters {k}  t {t[n]:+.3f}")
            ds = min(ds * 1.5, dsmax) if k <= 3 else ds * (0.7 if k >= 6 else 1)
            if stop(e, x[-1], x): break
        return rows, x, e, t


def capture(c, x):
    """the arrays E (coefficient k, harmonic) and X that ConvV.res forms on its way, read from its frame on return"""
    got = {}
    def prof(frame, event, arg):
        if event == "return" and frame.f_code is ConvV.res.__code__: got.update({k: frame.f_locals[k].copy() for k in ("E", "X", "c")})
    sys.setprofile(prof)
    try: c.res(x)
    finally: sys.setprofile(None)
    return got


def numerator(c, x, k):
    """the right side h_k of the equation at u^k, E_k (1 + 2 e1 (1 + k)) = h_k, for the even harmonics: it must vanish where 1 + 2 e1 (1 + k) does"""
    e1 = c.e / (1 - c.e); E = capture(c, x)["E"][:, c.v]; return E[k] * (1 + 2 * e1 * (1 + k)), E[k]


def pole_fit(e, wv, ek, p=3, drop=0):
    """w(e) = sum_(m <= p) b_m (e - ek)^m + r / (e - ek) by least squares: returns r, b_0 and the rms misfit, scaled by r's covariance"""
    d = np.asarray(e) - ek; A = np.stack([d ** m for m in range(p + 1)] + [1 / d], 1); sc = np.abs(A).max(0); co, *_ = np.linalg.lstsq(A / sc, np.asarray(wv), rcond=None)
    co = co / sc; res = np.asarray(wv) - A @ co; return co[-1], co[0], float(np.sqrt(np.mean(res ** 2)))


def planted(M, J, a, e, k, s, i=None):
    """ConvV with s added to the right side h_k of the E equation at u^k, in every even harmonic (or only harmonic i): a pole of known origin at e_k"""
    import conv_v
    src = open(conv_v.__file__).read(); old = "            f = 1 / (1 + 2 * e1 * (1 + k)); put(E"
    assert src.count(old) == 1; new = "            if k == PK: h = h + PS * PM\n" + old
    ns = {"__name__": "conv_v_planted", "PK": k, "PS": s}; src = src.replace(old, new)
    exec(compile(src, "conv_v_planted", "exec"), ns); c = ns["ConvV"](M, J, a, e); ns["PM"] = np.ones(len(c.v)) if i is None else (np.arange(len(c.v)) == i).astype(float)
    return c


def walk(B, x, e, targets, cv=None, tol=1e-11):
    """fixed-e Newton at each target in turn, each started from the straight-line continuation of the last two solutions"""
    out = []; xp, ep = x, e; xq = None
    for et in targets:
        guess = xp if xq is None else xp + (xp - xq) * (et - ep) / (ep - eq)
        c = cv(et) if cv else B.cv(et)
        for it in range(14):
            f, Jm = c.res(guess, True); d = Lu(Jm).solve(-f); guess = guess + d
            if abs(d[-1]) < tol and np.abs(d[:-1]).max() / max(1.0, np.abs(guess[:-1]).max()) < B.SX: break
        else: raise RuntimeError(f"Newton failed at e {et}: last omega step {abs(d[-1]):.1e}")
        xq, eq = xp, ep; xp, ep = guess, et; out.append((et, guess))
    return out


def row(B, x, e):
    """what the tables hold at a point: e, omega, the amplitude and the sizes of the fields and their tails"""
    c = B.cv(e); r = c.report(x); Y, Z, w = c.unpack(x)
    return dict(e=e, omega=x[-1], Delta=r["Delta"], A=r["A"], Ymax=np.abs(Y).max(), Zmax=np.abs(Z).max(), radius=r["radius"], tail_j=r["tail_j"], tail_mu=r["tail_mu"])


def trace(path):
    """branch 1 from e0 toward the fold, through it, and on along branch 2: rows, states and the fold's place"""
    M, J, a = int(KW["M"]), int(KW["J"]), float(KW["a"]); X, w, M0, J0, a0 = load(path); assert a == a0, (a, a0)
    e0 = float(KW.get("e0", -0.002)); out = KW["out"]; B = Branch(M, J, a, log=lambda m: print(m, flush=True)); B.SX = float(KW.get("sx", B.SX)); t0 = time.time()
    x, sw, sx, k = B.newton(start(B.cv(e0), X, w, e0, int(KW.get("nt", 10))), e0); print(f"start e {e0}: omega {x[-1]:.12f}, series {sum(w[j] * e0 ** j for j in range(len(w))):.12f}, steps {k} ({time.time() - t0:.0f} s)", flush=True)
    t = B.tangent(x, e0, np.append(np.zeros(B.n), -1.0)); rows = []; fold = []
    def stop(e, om, xx):
        if len(rows) > 2 and np.sign(rows[-1][0] - rows[-2][0]) != np.sign(rows[-2][0] - rows[-3][0]) and not fold: fold.append((rows[-2][0], rows[-2][1]))
        return bool(fold) and e > float(KW.get("e_end", -0.001)) or om > float(KW.get("w_cap", 60)) or len(rows) > int(KW.get("maxn", 900))
    rows, x, e, t = B.march(x, e0, t, stop, ds=float(KW.get("ds", 0.2)), dsmax=float(KW.get("dsmax", 0.4)), rows=rows, every=int(KW.get("every", 5)))
    np.savez(out + ".npz", e=np.array([r[0] for r in rows]), omega=np.array([r[1] for r in rows]), x=np.array([r[2] for r in rows]), M=M, J=J, a=a, fold=np.array(fold or [[np.nan, np.nan]]))
    print("fold (e, omega):", fold, f"{len(rows)} points, {B.nj} Jacobians, {time.time() - t0:.0f} s")


def branch2(path):
    """branch 2 at another truncation: the stored state `--at` rows past the fold, re-expanded in (M, J, a), then marched toward larger e"""
    M, J, a = int(KW["M"]), int(KW["J"]), float(KW["a"]); d = np.load(path); B0 = Branch(int(d["M"]), int(d["J"]), float(d["a"])); B = Branch(M, J, a, log=lambda m: print(m, flush=True)); B.SX = float(KW.get("sx", B.SX)); t0 = time.time()
    i = int(np.argmin(abs(d["e"] - d["fold"][0][0]))) + int(KW.get("at", 10)); e0 = float(d["e"][i]); x = d["x"][i]
    if (M, J, a) != (int(d["M"]), int(d["J"]), float(d["a"])): x = B.cv(e0).lift(B0.cv(e0), x)
    x, sw, sx, k = B.newton(x, e0, it=30); print(f"start e {e0:+.6f}: omega {x[-1]:.9f} (stored {d['omega'][i]:.9f}), {k} steps, last omega step {sw:.1e}", flush=True)
    t = B.tangent(x, e0, np.append(np.zeros(B.n), 1.0)); rows = []
    stop = lambda e, om, xx: e > float(KW.get("e_end", -0.03)) or om > float(KW.get("w_cap", 200)) or len(rows) > int(KW.get("maxn", 600))
    rows, x, e, t = B.march(x, e0, t, stop, ds=float(KW.get("ds", 0.2)), dsmax=float(KW.get("dsmax", 0.4)), rows=rows, every=int(KW.get("every", 5)))
    np.savez(KW["out"] + ".npz", e=np.array([r[0] for r in rows]), omega=np.array([r[1] for r in rows]), x=np.array([r[2] for r in rows]), M=M, J=J, a=a)
    print(f"{len(rows)} points to e {rows[-1][0]:+.6f} omega {rows[-1][1]:.6f}, {B.nj} Jacobians, {time.time() - t0:.0f} s")


def mutated(M, J, a, e):
    """ConvV with the u-derivative part of the kinetic term, 2 e delta Z, dropped from W: z = Z_k (1 + e) in place of Z_k (1 + e (1 + 2k))"""
    import conv_v
    src = open(conv_v.__file__).read(); old = "z = Z[k, o] * (1 + e * (1 + 2 * k)); d = dZ[k] * (1 + e * (1 + 2 * k)) if T else None"
    assert src.count(old) == 1; ns = {"__name__": "conv_v_mutated"}; exec(compile(src.replace(old, "z = Z[k, o] * (1 + e); d = dZ[k] * (1 + e) if T else None"), "conv_v_mutated", "exec"), ns)
    return ns["ConvV"](M, J, a, e)


def compare(path):
    """the fields of the series summed at e, polished by Newton in ConvV, and the period against the series' sum and large_d_period's Pade: one row per e"""
    from large_d_period import Period
    X, w, M0, J0, a0 = load(path); M, J = int(KW.get("M", M0)), int(KW.get("J", J0)); B = Branch(M, J, a0); mut = KW.get("mutate"); P = Period(1); rows = []
    if mut == "kinetic": B.cv = lambda e: mutated(M, J, a0, e)
    for e in [float(v) for v in KW["es"].split(",")]:
        c = B.cv(e); x0 = start(c, X, w, e, int(KW.get("nt", len(w)))); r0 = float(np.abs(c.res(x0)).max()); t0 = time.time()
        try: x, sw, sx, n = B.newton(x0, e, it=int(KW.get("it", 12))); ok = sw < 1e-11
        except (np.linalg.LinAlgError, ValueError): x, sw, n, ok = x0, np.nan, 0, False
        D = 2 + 1 / e; v, sp = P(D); om = 2 * float(np.pi) / float(v); ws = sum(float(w[j]) * e ** j for j in range(len(w)))
        rows.append([M, J, a0, int(KW.get("nt", len(w))), e, repr(D), repr(float(x[-1])), repr(ws), repr(om), f"{float(sp):.1e}", n, f"{sw:.1e}", f"{r0:.1e}", int(ok)]); print(*rows[-1], f"{time.time() - t0:.0f}s", flush=True)
    if KW.get("csv"):
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a") as f:
            if new: f.write("M,J,a,nt,e,D,omega_newton,omega_series_sum,omega_pade,pade_spread,newton_steps,last_step,start_residual,converged\n")
            for r in rows: f.write(",".join(map(str, r)) + "\n")
    return rows


def check_step1(path):
    """exit 1 unless every polished omega is within 3 Pade spreads and 1e-8 of the Pade's, and Newton converged"""
    rows = compare(path); bad = 0
    for r in rows:
        off = abs(float(r[6]) - float(r[8])) / float(r[8]); bar = 3 * float(r[9]) + 1e-8; bad += not (off <= bar and r[13]); print(f"e {r[4]:+.4f} omega {float(r[6]):.10f} off {off:.1e} bar {bar:.1e} {'ok' if off <= bar and r[13] else 'NO'}")
    print(("FAIL: " if bad else "PASS: ") + f"{bad} of {len(rows)} points outside their bars"); return int(bad > 0)


CFG = [(13, 20), (13, 30), (13, 40), (13, 60), (17, 30), (21, 30)]


def refine(path):
    """omega of the stored trace's states re-solved at other J and M, one row per state and truncation: where the truncation stops being converged"""
    d = np.load(path); B0 = Branch(int(d["M"]), int(d["J"]), float(d["a"])); a = float(d["a"]); i0 = int(np.argmin(abs(d["e"] - d["fold"][0][0])))
    cfg = [tuple(int(v) for v in c.split("x")) for c in KW["cfg"].split(",")] if "cfg" in KW else CFG; rows = []
    for off in [int(v) for v in KW["at"].split(",")]:
        i = i0 + off if off > -999 else len(d["e"]) - 1; e = float(d["e"][i]); x0, sw, sx, k = B0.newton(d["x"][i], e); r = row(B0, x0, e)
        for M, J in cfg:
            B = Branch(M, J, a); t0 = time.time()
            try: x = B.cv(e).lift(B0.cv(e), x0); x, sw, sx, k = B.newton(x, e, it=25); ok = sw < 1e-11 and sx < B.SX; om = x[-1]
            except (np.linalg.LinAlgError, ValueError): om, sw, k, ok = np.nan, np.nan, 0, False
            rows.append([off, int(i > i0), repr(e), repr(float(x0[-1])), M, J, a, repr(float(om)), f"{om - x0[-1]:+.2e}", f"{sw:.1e}", k, int(ok), f"{r['radius']:.4f}", f"{r['tail_j']:.2e}"]); print(*rows[-1], f"{time.time() - t0:.0f}s", flush=True)
    if KW.get("csv"):
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a") as f:
            if new: f.write("rows_from_fold,branch,e,omega_base,M,J,a,omega,diff,last_step,newton_steps,converged,radius_v,tail_j\n")
            for r in rows: f.write(",".join(map(str, r)) + "\n")


def controls(path):
    """at one e near the fold, with both branches' states: (1) Newton from branch 1's state must return to branch 1, (2) from a state A + 3 B (X = A +- B sqrt) it must not be reported converged unless the residual says so.  --mutate=flip starts (1) on branch 2, --mutate=accept reports every end as converged"""
    d = np.load(path); a = float(d["a"]); B = Branch(int(d["M"]), int(d["J"]), a); i0 = int(np.argmin(abs(d["e"] - d["fold"][0][0]))); i1 = i0 - int(KW.get("back", 10)); e = float(d["e"][i1])
    j = i0 + 1 + int(np.argmin(abs(d["e"][i0 + 1:] - e))); x1, *_ = B.newton(d["x"][i1], e); x2, *_ = B.newton(d["x"][j], e); c = B.cv(e); r1 = np.abs(c.res(x1)).max(); mut = KW.get("mutate"); rng = np.random.default_rng(0); bad = 0
    print(f"e {e:+.6f}: omega branch 1 {x1[-1]:.9f}, branch 2 {x2[-1]:.9f} (stored e of the second {d['e'][j]:+.6f})")
    g = (x2 if mut == "flip" else x1) * (1 + 1e-3 * rng.standard_normal(len(x1))); x, sw, sx, k = B.newton(g, e, it=20); dw = abs(x[-1] - x1[-1]); ok = dw < 1e-8; bad += not ok
    print(f"control 1, start near branch {'2' if mut == 'flip' else '1'}: ends at omega {x[-1]:.9f}, off branch 1 by {dw:.1e}: {'PASS' if ok else 'FAIL: did not return to branch 1'}")
    g = 2 * x1 - x2; x, sw, sx, k = B.newton(g, e, it=int(KW.get("it", 3))); res = np.abs(c.res(x)).max(); flag = (sw < 1e-11 and sx < B.SX) or mut == "accept"; ok = (not flag) or res <= 10 * r1 + 1e-9; bad += not ok
    which = "branch 1" if abs(x[-1] - x1[-1]) < 1e-6 else "branch 2" if abs(x[-1] - x2[-1]) < 1e-6 else "neither"
    print(f"control 2, start A + 3 B: after {k} steps omega {x[-1]:.9f} ({which}), residual {res:.1e} (branch 1's own {r1:.1e}), reported converged {bool(flag)}: {'PASS' if ok else 'FAIL: counted converged with a large residual'}")
    return int(bad > 0)


def pade_sheet(P, e, second):
    """the five fractions of large_d_period.Period at e on the first sheet, or at 1/z on the second: median and the two ends"""
    from mpmath import mpf, sqrt
    e = mpf(e); t = sqrt((e + P.A) / ((1 - e) * P.A)); z = (t - 1) / (t + 1); z = 1 / z if second else z
    r = sorted((sum(x * z ** i for i, x in enumerate(p)) / sum(x * z ** i for i, x in enumerate(q)) for p, q in P.P), key=lambda v: v.real)
    return float(r[2].real), float(r[0].real), float(r[-1].real)


def merge(files, dst, drop=()):
    rows = [list(csv.reader(open(f))) for f in files]; head = [h for h in rows[0][0] if h not in drop]; keep = [i for i, h in enumerate(rows[0][0]) if h not in drop]
    with open(dst, "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(head)
        for r in rows:
            for v in r[1:]: w.writerow([x.replace("np.float64(", "").rstrip(")") if "np.float64" in x else x for x in (v[i] for i in keep)])
    print(dst, sum(len(r) - 1 for r in rows), "rows")


def tables():
    """the tracked tables, from the raw run files: --poles= --step1= --resolution= --series= --resonance= (comma lists of csv) and --trace= (the npz of trace)"""
    from large_d_period import Period
    D = os.path.join(HERE, "data"); out = lambda n: os.path.join(D, n)
    merge(KW["poles"].split(","), out("second_branch_poles.csv")); merge(KW["step1"].split(","), out("second_branch_step1.csv"))
    merge(KW["resolution"].split(","), out("second_branch_resolution.csv")); merge(KW["series"].split(","), out("second_branch_series_poles.csv"))
    merge(KW["resonance"].split(","), out("second_branch_resonance.csv"), drop=("Ymax_minus", "Ymax_plus", "Ymax_pole_minus", "Ymax_pole_plus"))
    d = np.load(KW["trace"]); a = float(d["a"]); B = Branch(int(d["M"]), int(d["J"]), a); i0 = int(np.argmin(abs(d["e"] - d["fold"][0][0]))); P = Period(1); n = 0
    with open(out("second_branch_branch2.csv"), "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(["rows_from_fold", "branch", "e", "D", "omega", "Delta", "A", "Ymax", "Zmax", "radius_v", "tail_j", "tail_mu", "pade_median", "pade_low", "pade_high"])
        for i in range(len(d["e"])):
            e = float(d["e"][i]); r = row(B, d["x"][i], e); pm, pl, ph = pade_sheet(P, e, i > i0); n += 1
            w.writerow([i - i0, 2 if i > i0 else 1, repr(e), repr(2 + 1 / e), repr(float(r["omega"])), repr(float(r["Delta"])), repr(float(r["A"])), f"{r['Ymax']:.6e}", f"{r['Zmax']:.6e}", f"{r['radius']:.6f}", f"{r['tail_j']:.4e}", f"{r['tail_mu']:.4e}", f"{pm:.9g}", f"{pl:.9g}", f"{ph:.9g}"])
    print(out("second_branch_branch2.csv"), n, "rows")
    with open(out("second_branch_sheets.csv"), "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(["solution", "sheet", "e", "D", "omega_median", "omega_low", "omega_high"]); n = 0
        for k in (1, 2, 3, 4):
            Pk = Period(k)
            for sheet in (1, 2) if k == 1 else (1,):
                for i in range(61):
                    e = -float(Pk.A) * 0.9995 * (1 - i / 62)
                    pm, pl, ph = pade_sheet(Pk, e, sheet == 2)
                    if (ph - pl) / abs(pm) > 0.01 and sheet == 1: continue
                    w.writerow([k, sheet, repr(e), repr(2 + 1 / e), f"{pm:.9g}", f"{pl:.9g}", f"{ph:.9g}"]); n += 1
    print(out("second_branch_sheets.csv"), n, "rows")


ROFF = [1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6]
RES_HEAD = "k,e_k,rel_offset,e_minus,e_plus,omega_minus,omega_plus,omega_slope,Ymax_minus,Ymax_plus,Ymax_pole_minus,Ymax_pole_plus,h0,E0_pole_minus,E0_pole_plus"


def resonance(path):
    """the fields next to e_k = -1/(2k + 1), walked in from both sides at six offsets o |e_k|: omega, its slope across e_k, the largest Y coefficient times the distance from e_k (constant for a simple pole),
    and the u^k right side h0 of the lowest harmonic, which does not vanish at e_k; E0_pole is the lowest harmonic of E_k times the distance"""
    d = np.load(path); B = Branch(int(d["M"]), int(d["J"]), float(d["a"])); rows = []
    for k in [int(v) for v in KW["k"].split(",")]:
        ek = -1.0 / (2 * k + 1); i = int(np.argmin(abs(d["e"] - ek * (1 + ROFF[0])))); x = d["x"][i]; x, *_ = B.newton(x, float(d["e"][i])); sol = {}
        for sgn in (1, -1):
            for o in ROFF: e = ek * (1 + sgn * o); x, *_ = B.newton(x, e); sol[sgn, o] = (e, x.copy())
            x = sol[1, ROFF[-1]][1] if sgn == 1 else x
        for o in ROFF:
            (em, xm), (ep, xp) = sol[1, o], sol[-1, o]; Ym = np.abs(B.cv(em).unpack(xm)[0]).max(); Yp = np.abs(B.cv(ep).unpack(xp)[0]).max(); h, E = numerator(B.cv(ep), xp, k); hm_, Em = numerator(B.cv(em), xm, k)
            rows.append([k, repr(ek), o, repr(em), repr(ep), repr(float(xm[-1])), repr(float(xp[-1])), repr(float((xp[-1] - xm[-1]) / (ep - em))), f"{Ym:.6e}", f"{Yp:.6e}", f"{Ym * abs(em - ek):.6e}", f"{Yp * abs(ep - ek):.6e}", f"{abs(h[0]):.6f}", f"{abs(Em[0]) * abs(em - ek):.6e}", f"{abs(E[0]) * abs(ep - ek):.6e}"])
            print(*rows[-1], flush=True)
    if KW.get("csv"):
        with open(KW["csv"], "w") as f: f.write(RES_HEAD + "\n"); f.writelines(",".join(map(str, r)) + "\n" for r in rows)


def check_resonance(path):
    """exit 1 unless, for every k of the table, the mean over both sides of E_k's lowest harmonic times its distance from e_k (the first-order difference of the sides cancels) is the same to 2% at the three closest offsets (a simple pole of the field) and not zero,
    and omega's slope across e_k is the same to 5% there (omega has no pole).  --mutate=smooth multiplies the pole column by the offset, a field with no pole"""
    rows = list(csv.DictReader(open(path))); bad = 0
    for k in sorted({int(r["k"]) for r in rows}):
        R = [r for r in rows if int(r["k"]) == k][-3:]; f = (lambda r: float(r["rel_offset"])) if KW.get("mutate") == "smooth" else (lambda r: 1.0)
        pole = [(float(r["E0_pole_minus"]) + float(r["E0_pole_plus"])) / 2 * f(r) for r in R]; slope = [float(r["omega_slope"]) for r in R]
        sp = (max(pole) - min(pole)) / np.mean(pole); ss = (max(slope) - min(slope)) / abs(np.mean(slope)); ok = sp < 0.02 and np.mean(pole) > 0 and ss < 0.05; bad += not ok
        print(f"k {k}: E_k x distance {np.mean(pole):.4e} (spread {sp:.1e}), omega slope {np.mean(slope):.5f} (spread {ss:.1e}): {'PASS' if ok else 'FAIL'}")
    return int(bad > 0)


def onset(path):
    """the order at which a pole of strength r at e_k would outgrow the series' own coefficients: |r| (2k + 1)^(j + 1) = |w_j|, with w_j carried on from order 70 as w_70 n_s^(j - 70) (70 / j)^(3/2), the sqrt point's growth.
    r is the bound |r_k| + 2 sigma of each fit setting of --poles= (second_branch_series_poles.csv), so this is an order for the bound and says nothing of the pole's actual strength.  Writes --csv="""
    from mpmath import mp, mpf, nstr
    mp.dps = 40; w = [mpf(v) for v in json.load(open(path))["w"]]; rows = []
    for r in csv.DictReader(open(KW["poles"])):
        bound = abs(mpf(r["r_k"])) + 2 * mpf(r["sigma"]); k = int(r["k"]); n = abs(mpf(r["n_s"])); j = 70
        while j < 5000 and bound * (2 * k + 1) ** (j + 1) < abs(w[70]) * n ** (j - 70) * (mpf(70) / j) ** 1.5: j += 1
        rows.append([r["lo"], r["hi"], r["p"], k, nstr(bound, 4), j]); print(*rows[-1])
    with open(KW.get("csv", os.path.join(HERE, "data", "second_branch_onset.csv")), "w") as f:
        f.write("lo,hi,p,k,r_bound,onset_order\n"); f.writelines(",".join(map(str, r)) + "\n" for r in rows)


KS = (9, 10, 11, 12, 15, 20, 30)


def series_fit(w, n, lo, hi, p, ks, plant=None):
    """w_j = n^j j^(-3/2) (c_0 + c_1/j + .. + c_p/j^p) + sum_k r_k (2k+1) (-(2k+1))^j over orders lo..hi, least squares in mpmath; plant = (k, r) adds a pole r/(e - e_k) to the data first"""
    from mpmath import mpf, matrix, qr_solve
    js = list(range(lo, hi + 1)); A = matrix(len(js), p + 1 + len(ks)); y = matrix(len(js), 1)
    for i, j in enumerate(js):
        wj = w[j]
        if plant: ek = mpf(-1) / (2 * plant[0] + 1); wj = wj + (-plant[1] / ek) * ek ** (-j)
        y[i] = wj / n ** j * mpf(j) ** mpf("1.5")
        for m in range(p + 1): A[i, m] = mpf(j) ** (-m)
        for c, k in enumerate(ks): A[i, p + 1 + c] = (2 * k + 1) * (mpf(2 * k + 1) / abs(n)) ** j * mpf(j) ** mpf("1.5")
    sc = [max(abs(A[i, c]) for i in range(len(js))) for c in range(A.cols)]
    for c in range(A.cols):
        for i in range(len(js)): A[i, c] /= sc[c]
    x, res = qr_solve(A, y); Gi = (A.T * A) ** -1; dof = A.rows - A.cols
    return [x[c] / sc[c] for c in range(A.cols)], res, [mp_sqrt(res ** 2 / dof * Gi[c, c]) / sc[c] for c in range(A.cols)]


def mp_sqrt(v):
    from mpmath import sqrt
    return sqrt(v)


def series_poles(path):
    """the strength r_k of a pole of omega at e_k = -1/(2k+1) as the series' coefficients see it, one k at a time beside the sqrt point's smooth model; n_s is the minimum of the model's misfit with no pole term"""
    from mpmath import mp, mpf, nstr
    mp.dps = 80; w = [mpf(v) for v in json.load(open(path))["w"]]; lo, hi, p = int(KW.get("lo", 30)), int(KW.get("hi", 70)), int(KW.get("p", 6)); a, b = mpf("-18.4"), mpf("-18.2"); g = (mp_sqrt(5) - 1) / 2
    for _ in range(60):
        c1, c2 = b - g * (b - a), a + g * (b - a)
        if series_fit(w, c1, lo, hi, p, [])[1] < series_fit(w, c2, lo, hi, p, [])[1]: b = c2
        else: a = c1
    n = (a + b) / 2; rows = []; mut = KW.get("mutate"); kp = int(KW.get("k", 10)); rp = mpf(KW.get("plant", "1e-13"))
    for k in KS:
        x, res, sig = series_fit(w, n, lo, hi, p, [k]); xp = series_fit(w, n, lo, hi, p, [k], None if mut == "blind" else (kp, rp))[0] if k == kp else None
        rows.append([lo, hi, p, nstr(n, 10), nstr(res, 3), k, nstr(x[-1], 4), nstr(sig[-1], 3), "" if xp is None else nstr(xp[-1] - x[-1], 6)]); print(*rows[-1])
    if KW.get("csv"):
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a") as f:
            if new: f.write("lo,hi,p,n_s,misfit,k,r_k,sigma,planted_minus_r\n")
            for r in rows: f.write(",".join(map(str, r)) + "\n")
    return rows, rp


def check_series(path):
    """a pole planted into the coefficients must come back to 1% (else FAIL, exit 1); --mutate=blind plants nothing"""
    rows, rp = series_poles(path); got = [r for r in rows if r[8] != ""][0][8]; bad = abs(float(got) - float(rp)) > 0.01 * float(rp)
    print(("FAIL: " if bad else "PASS: ") + f"planted {float(rp):.1e} at k {KW.get('k', 10)}, recovered {float(got):+.4e}"); return int(bad)


OFFS = [0.03, 0.02, 0.012, 0.007, 0.004, 0.002, 0.001]
PLANT = 1e-9


def scan(path):
    """omega at 14 points either side of e_k = -1/(2k+1) on branch 1 (fixed-e Newton, walked across e_k), then pole fits of every (p, drop) with and without a pole of strength PLANT added to the data"""
    M, J, a, k = int(KW["M"]), int(KW["J"]), float(KW["a"]), int(KW["k"]); d = np.load(path); B0 = Branch(int(d["M"]), int(d["J"]), float(d["a"])); B = Branch(M, J, a); ek = -1.0 / (2 * k + 1)
    es = [ek * (1 + o) for o in OFFS] + [ek * (1 - o) for o in OFFS[::-1]]; i = int(np.argmin(abs(d["e"] - es[0]))); e0 = float(d["e"][i]); x = d["x"][i]
    if (M, J) != (int(d["M"]), int(d["J"])): x = B.cv(e0).lift(B0.cv(e0), x)
    x, sw, sx, n = B.newton(x, es[0], it=25); got = [(es[0], x)] + walk(B, x, es[0], es[1:]); e = np.array([g[0] for g in got]); w = np.array([g[1][-1] for g in got]); h = []
    for ee, xx in got: hk, Ek = numerator(B.cv(ee), xx, k); h.append((float(np.abs(hk).max()), float(np.abs(Ek).max())))
    rows = []; q = float(KW.get("plant", PLANT)) * (0.0 if KW.get("mutate") == "blind" else 1.0)
    for p in (3, 4, 5):
        for drop in (0, 1, 2):
            m = np.ones(len(e), bool); m[:drop] = m[len(e) - drop:] = False
            r, b0, rms = pole_fit(e[m], w[m], ek, p); rp = pole_fit(e[m], w[m] + q / (e[m] - ek), ek, p)[0]
            rows.append([M, J, a, k, ek, p, drop, r, rms, b0, float(KW.get("plant", PLANT)), rp])
    out = KW.get("csv")
    if out:
        new = not os.path.exists(out)
        with open(out, "a") as f:
            if new: f.write("M,J,a,k,e_k,p,drop,r,rms,omega_at_pole,planted,r_with_planted\n")
            for r in rows: f.write(",".join(repr(v) if isinstance(v, float) else str(v) for v in r) + "\n")
    if KW.get("samples"): json.dump(dict(M=M, J=J, a=a, k=k, e=e.tolist(), omega=w.tolist(), h_max=[v[0] for v in h], E_max=[v[1] for v in h]), open(KW["samples"], "w"))
    rr = np.array([r[7] for r in rows]); rp = np.array([r[11] for r in rows]); print(f"M {M} J {J} k {k}: r over {len(rows)} fits: median {np.median(rr):+.2e}, range {rr.min():+.2e} to {rr.max():+.2e}; with {q:+.1e} planted: median {np.median(rp):+.3e}")
    return rr, rp, q


def check_scan(path):
    """the planted pole must come back to 3% from every fit, else FAIL (exit 1); --mutate=blind plants nothing and so must fail"""
    rr, rp, q = scan(path); bad = np.abs(rp - rr - float(KW.get("plant", PLANT))) > 0.03 * float(KW.get("plant", PLANT))
    print(("FAIL: " if bad.any() else "PASS: ") + f"planted {float(KW.get('plant', PLANT)):.1e}, recovered {np.median(rp - rr):+.3e} (worst fit off by {np.abs(rp - rr - float(KW.get('plant', PLANT))).max():.1e})"); return int(bad.any())


if __name__ == "__main__":
    if ARGS and ARGS[0] == "trace": trace(ARGS[1])
    elif ARGS and ARGS[0] == "scan": scan(ARGS[1])
    elif ARGS and ARGS[0] == "onset": onset(ARGS[1])
    elif ARGS and ARGS[0] == "resonance": resonance(ARGS[1])
    elif ARGS and ARGS[0] == "check_resonance": sys.exit(check_resonance(ARGS[1]))
    elif ARGS and ARGS[0] == "tables": tables()
    elif ARGS and ARGS[0] == "refine": refine(ARGS[1])
    elif ARGS and ARGS[0] == "controls": sys.exit(controls(ARGS[1]))
    elif ARGS and ARGS[0] == "compare": compare(ARGS[1])
    elif ARGS and ARGS[0] == "check_step1": sys.exit(check_step1(ARGS[1]))
    elif ARGS and ARGS[0] == "branch2": branch2(ARGS[1])
    elif ARGS and ARGS[0] == "series_poles": series_poles(ARGS[1])
    elif ARGS and ARGS[0] == "check_series": sys.exit(check_series(ARGS[1]))
    elif ARGS and ARGS[0] == "check_pole": sys.exit(check_scan(ARGS[1]))
    elif ARGS and ARGS[0] == "series": series(ARGS[1], ARGS[2])
    else: sys.exit(__doc__)
