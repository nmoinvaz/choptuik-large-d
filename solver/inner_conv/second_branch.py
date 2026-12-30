#!/usr/bin/env python3
"""second_branch.py: what solution 1's period series in e = 1/(D - 2) meets at its square-root point, and the other branch there (#1326).

The coefficients X_j of the fields come from large_d_series.run (exact orders at D = infinity); the finite-e fields are polished with conv_v.ConvV, which takes any e.

    second_branch.py series STATE OUT.npz [--M= --J= --a= --K= --prec= --every=10]   large_d_series.run with the fields of every order stored (npz, float64)
"""
import json, os, sys, time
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
        with open(KW["csv"], "a") as f:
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
    elif ARGS and ARGS[0] == "series_poles": series_poles(ARGS[1])
    elif ARGS and ARGS[0] == "check_series": sys.exit(check_series(ARGS[1]))
    elif ARGS and ARGS[0] == "check_pole": sys.exit(check_scan(ARGS[1]))
    elif ARGS and ARGS[0] == "series": series(ARGS[1], ARGS[2])
    else: sys.exit(__doc__)
