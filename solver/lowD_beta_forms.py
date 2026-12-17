#!/usr/bin/env python3
"""Which law the decay rate beta of the centre slope's harmonics follows toward D = 3 (notes/LOW_D.md section 21): six
candidate forms scored by a rule registered before any real row was fitted (raw I1273-mac-beta/criteria.md at
844d3afc, amended at 3dfd662f after planted runs only), with planted truth first.

    python3 solver/lowD_beta_forms.py planted [--plants=S1,LG] [--cases=clean,het,B1,B2] [--seeds=20]
        [--readings=hi,all,m384] [--posthoc] [--mutate=swap|design|sigma]
    python3 solver/lowD_beta_forms.py fit [CSV] [--out=hp/data/beta_forms_lowD.csv]

The fitted quantity is y = beta / sqrt(e), e = float(D) - 3 (the states were solved at the double), from the column
beta_over_sqrt_e of hp/data/f1_beta_lowD.csv. With s = sqrt(e) and L = ln(1/e) the forms are
    S1  c + c a s            S2  c + c a s + c b e        LG  c + c a / L
    PW  c e^(p - 1/2)        PW1 e^(p - 1/2)(c + c a s)   LS  c + c a s L
each by weighted least squares (la.lstsq; p by a scan of 0.20-0.80 and golden-section search). The weights are the
trapezoid widths in ln e over the reading's rows, so the walk's 58 rows 3.125e-5 apart weigh what their span in ln e
does. sigma, the unit of every score, is the pseudo-residual estimate of the row scatter on 3.0135 <= D <= 3.2 (Gasser,
Sroka and Jennen-Steinmetz, Biometrika 73, 625 (1986)); a row below D 3.0135 has the unit sqrt(sigma^2 + sigma_w^2),
sigma_w the walk's rms about its own line in D. Readings: hi, the rows with D >= 3.0135; all, every row.
Scores per form and reading: Q the weighted rms residual on e <= 0.1 in sigma; Z the runs test z of its residuals binned
by 0.1 in ln e (Wald and Wolfowitz, Ann. Math. Stat. 11, 147 (1940)); H the held-out prediction toward D = 3 (fit on
cut < e <= 0.1, predict e <= cut; cuts 0.02, 0.03, and 0.0135 in all); S the range of y(3.005) over the windows
e <= 0.05, 0.1, 0.2 over its noise std. Rule: admissible if Q <= 2, Z >= -2, p off the scan's edge; no pick if none
is or the best H > 3; the forms within 1.5x the best H, less any that nests another of them, are the pick (if one,
with S <= 3) or a tie.

planted: each form planted through published values of y at D 3.0135, 3.05 and 3.10, with the real sigma's iid noise on
every row (het: each region's own) and the walk's correlated noise below D 3.0135; B1 and B2 add a bias doubling every
0.002 in D toward D = 3 (3e-7 and 6.2e-5 at D 3.0155). Exits 1 unless every clean and het plant is picked in >= 90% of
the seeds with another single pick in <= 5%. Controls, each must exit 1: --mutate=swap expects LG for planted S1 and S1
for LG, --mutate=design fits S1 with e in place of sqrt(e), --mutate=sigma scores with sigma / 10.
fit: the real rows in both readings, the verdict of the registered rule, and the CSV. Outside that rule it also scores
the reading m384 (the rows of M >= 384 only) and the post-hoc form S1B, beta = b0 + c sqrt(e)(1 + a sqrt(e)) (--posthoc
adds S1B to a planted run).
"""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(HERE, "proof"))
import la  # noqa: E402

CSV = os.path.join(ROOT, "hp", "data", "f1_beta_lowD.csv")
OUT = os.path.join(ROOT, "hp", "data", "beta_forms_lowD.csv")
FORMS = ("S1", "S2", "LG", "PW", "PW1", "LS")
# S1B, beta = b0 + c sqrt(e)(1 + a sqrt(e)), a constant offset in beta such as the fixed k window's estimator bias, was
# added after the registered rule had read the real rows (--posthoc): it is not a candidate of that rule
POSTHOC = ("S1B",)
ACTIVE = list(FORMS)
NPAR = {"S1": 2, "S2": 3, "LG": 2, "PW": 2, "PW1": 3, "LS": 2, "S1B": 3}
NESTS = {"S2": ("S1",), "PW1": ("S1", "PW"), "S1B": ("S1",)}       # a form and the forms it contains
WINDOWS = (0.05, 0.1, 0.2)
E_HI = 0.0135                                     # the walk's rows below D 3.0135 are uncertain
CUTS = {"hi": (0.02, 0.03), "all": (0.0135, 0.02, 0.03), "m384": (0.02, 0.03)}
SIGMA_ROWS = (0.0135, 0.2)                        # rows whose scatter defines sigma
HET = ((0.0135, 0.03), (0.03, 0.05), (0.05, 0.2))   # regions of the het case's noise (amendment A3)
WALK = (0.00915625, 0.0109375)                    # the 58 evenly spaced walk rows, for the walk's noise model
P_LO, P_HI, P_STEP = 0.20, 0.80, 0.02
ANCHORS = ((0.0135, 0.1651), (0.05, 0.1624), (0.10, 0.1591))  # LOW_D.md sections 21 and 20
E_PRED = (0.005, 0.001)
TOL = 1e-12
GR = (math.sqrt(5) - 1) / 2


class Data:
    """the rows of one data set: e, y and their logarithms, the reading's masks and weights"""

    def __init__(self, e, y, M=None):
        o = np.argsort(e)
        self.e, self.y = np.asarray(e, float)[o], np.asarray(y, float)[o]
        self.M = None if M is None else np.asarray(M)[o]
        self.s = np.sqrt(self.e)
        self.x = np.array([la.flog(float(v)) for v in self.e])    # ln e
        self.L = -self.x
        self.unit = None
        self._pow = {}

    def pw(self, p, idx):
        """e^(p - 1/2) on the rows idx, each power correctly rounded (la.fpow_columns), cached by p"""
        if p not in self._pow:
            self._pow[p] = la.fpow_columns(self.e, [p - 0.5])[0]
        return self._pow[p][idx]

    def reading(self, name):
        if name == "m384":                    # outside the registered rule: the rows of M >= 384 only
            return np.flatnonzero(self.M >= 384)
        return np.flatnonzero(self.e >= E_HI - TOL) if name == "hi" else np.arange(len(self.e))


def weights(x):
    """trapezoid widths of the sorted points x; the two ends get half their one-sided gap"""
    w = np.empty_like(x)
    w[1:-1] = (x[2:] - x[:-2]) / 2
    w[0], w[-1] = (x[1] - x[0]) / 2, (x[-1] - x[-2]) / 2
    return w


def basis(form, e, s, L, pw=None, mutate=None):
    one = np.ones_like(e)
    if form == "S1":
        return np.c_[one, e if mutate == "design" else s]
    if form == "S2":
        return np.c_[one, s, e]
    if form == "LG":
        return np.c_[one, 1 / L]
    if form == "LS":
        return np.c_[one, s * L]
    if form == "S1B":
        return np.c_[1 / s, one, s]
    if form == "PW":
        return np.c_[pw]
    return np.c_[pw, pw * s]


def pred_basis(form, e, p, mutate=None):
    e = np.atleast_1d(np.asarray(e, float))
    pw = la.fpow_columns(e, [p - 0.5])[0] if p is not None else None
    return basis(form, e, np.sqrt(e), -np.array([la.flog(float(v)) for v in e]), pw, mutate)


def solve(d, form, idx, w, p=None, mutate=None):
    A = basis(form, d.e[idx], d.s[idx], d.L[idx], d.pw(p, idx) if p is not None else None, mutate)
    rw = np.sqrt(w[idx])
    r = la.lstsq(A * rw[:, None], d.y[idx] * rw, cov=True)
    res = d.y[idx] - A @ r.x
    return r, A, res, math.sqrt(float(np.sum(w[idx] * res ** 2) / np.sum(w[idx])))


def fit(d, form, idx, w, mutate=None):
    """the form's weighted fit on rows idx: coefficients, p, residuals, weighted rms, and the matrix of its noise std"""
    p, edge = None, False
    if form in ("PW", "PW1"):
        grid = [round(P_LO + k * P_STEP, 10) for k in range(int(round((P_HI - P_LO) / P_STEP)) + 1)]
        rms = [solve(d, form, idx, w, q)[3] for q in grid]
        i = int(np.argmin(rms))
        if i in (0, len(grid) - 1):
            p, edge = grid[i], True
        else:
            a, b = grid[i - 1], grid[i + 1]
            c, dd = b - GR * (b - a), a + GR * (b - a)
            fc, fd = solve(d, form, idx, w, c)[3], solve(d, form, idx, w, dd)[3]
            while b - a > 1e-6:
                if fc < fd:
                    b, dd, fd = dd, c, fc
                    c = b - GR * (b - a)
                    fc = solve(d, form, idx, w, c)[3]
                else:
                    a, c, fc = c, dd, fd
                    dd = a + GR * (b - a)
                    fd = solve(d, form, idx, w, dd)[3]
            p = (a + b) / 2
    r, A, res, rms = solve(d, form, idx, w, p, mutate)
    J, cov = A, r.cov
    if p is not None:
        # the noise std of a prediction includes p's: the Jacobian gains the column dy/dp = y ln e
        J = np.c_[A, (A @ r.x) * d.x[idx]]
        rw = np.sqrt(w[idx])
        cov = la.lstsq(J * rw[:, None], d.y[idx] * rw, cov=True).cov
    W = w[idx]
    u = d.unit[idx] if d.unit is not None else np.ones_like(W)
    mid = (J * (W ** 2 * u ** 2)[:, None]).T @ J
    return dict(form=form, x=r.x, p=p, edge=edge, res=res, rms=rms, C=cov @ mid @ cov, idx=idx, mutate=mutate)


def predict(f, e):
    return pred_basis(f["form"], e, f["p"], f["mutate"]) @ f["x"]


def pred_std(f, e):
    """the std of the prediction from iid row noise of the rows' units, through the weighted fit (and through p)"""
    g = pred_basis(f["form"], e, f["p"], f["mutate"])
    if f["p"] is not None:
        g = np.c_[g, (g @ f["x"]) * np.array([la.flog(float(v)) for v in np.atleast_1d(e)])]
    return np.sqrt(np.einsum("ij,jk,ik->i", g, f["C"], g))


def coeffs(f):
    """c, a, b, p of the form as written in criteria.md"""
    x, form = f["x"], f["form"]
    if form == "S1B":
        return x[1], x[2] / x[1], float("nan"), float("nan")
    c = x[0]
    a = x[1] / c if len(x) > 1 else float("nan")
    b = x[2] / c if len(x) > 2 else float("nan")
    return c, a, b, f["p"] if f["p"] is not None else float("nan")


def sigma_est(d, rng=SIGMA_ROWS):
    """the pseudo-residual estimate of the row scatter on the rows with e in rng"""
    m = np.flatnonzero((d.e >= rng[0] - TOL) & (d.e <= rng[1] + TOL))
    x, y = d.x[m], d.y[m]
    a = (x[2:] - x[1:-1]) / (x[2:] - x[:-2])
    b = 1 - a
    eps = a * y[:-2] + b * y[2:] - y[1:-1]
    return math.sqrt(float(np.mean(eps ** 2 / (1 + a ** 2 + b ** 2))))


def runs_z(d, f, w):
    idx = f["idx"]
    x = d.x[idx]
    k = np.floor((x - x.min()) / 0.1 + 1e-9).astype(int)
    signs = []
    for b in np.unique(k):
        m = k == b
        signs.append(float(np.sum(w[idx][m] * f["res"][m])) >= 0)
    n1, n2 = sum(signs), len(signs) - sum(signs)
    if n1 == 0 or n2 == 0:
        return -math.inf
    n = n1 + n2
    runs = 1 + sum(signs[i] != signs[i - 1] for i in range(1, n))
    mu = 2 * n1 * n2 / n + 1
    var = 2 * n1 * n2 * (2 * n1 * n2 - n) / (n * n * (n - 1))
    return (runs - mu) / math.sqrt(var)


def score(d, reading, sigma, sigma_w, mutate=None):
    """every form's fits and scores in one reading; returns {form: dict}. A row's unit is sigma, and
    sqrt(sigma^2 + sigma_w^2) below D 3.0135, where the walk's correlated scatter sigma_w adds to it"""
    rows = d.reading(reading)
    w = np.zeros_like(d.e)
    w[rows] = weights(d.x[rows])
    d.unit = np.where(d.e < E_HI - TOL, math.hypot(sigma, sigma_w), sigma)
    out = {}
    for form in ACTIVE:
        fw = {}
        for emax in WINDOWS:
            fw[emax] = fit(d, form, rows[d.e[rows] <= emax + TOL], w, mutate)
        f1 = fw[0.1]
        hs = []
        for cut in CUTS[reading]:
            tr = rows[(d.e[rows] > cut + TOL) & (d.e[rows] <= 0.1 + TOL)]
            ho = rows[d.e[rows] <= cut + TOL]
            ft = fit(d, form, tr, w, mutate)
            r = predict(ft, d.e[ho]) - d.y[ho]
            hs.append(math.sqrt(float(np.sum(w[ho] * (r / d.unit[ho]) ** 2) / np.sum(w[ho]))))
        y5 = [float(predict(fw[m], E_PRED[0])[0]) for m in WINDOWS]
        S = (max(y5) - min(y5)) / float(pred_std(fw[0.05], E_PRED[0])[0])
        i1 = f1["idx"]
        Q = math.sqrt(float(np.sum(w[i1] * (f1["res"] / d.unit[i1]) ** 2) / np.sum(w[i1])))
        Z = runs_z(d, f1, w)
        edge = any(fw[m]["edge"] for m in WINDOWS)
        out[form] = dict(fits=fw, Q=Q, Z=Z, H=math.sqrt(float(np.mean(np.square(hs)))), h=hs, S=S, edge=edge,
                         ok=Q <= 2 and Z >= -2 and not edge,
                         pred={ep: dict(y=float(predict(f1, ep)[0]),
                                        lo=min(float(predict(fw[m], ep)[0]) for m in WINDOWS),
                                        hi=max(float(predict(fw[m], ep)[0]) for m in WINDOWS),
                                        std=float(pred_std(f1, ep)[0])) for ep in E_PRED})
    return out


def rule(sc, forms=None):
    """(outcome, forms): outcome pick, tie, none or unstable, among forms (default ACTIVE)"""
    ok = [f for f in (forms or ACTIVE) if sc[f]["ok"]]
    if not ok:
        return "none", []
    best = min(sc[f]["H"] for f in ok)
    if best > 3:
        return "none", []
    T = [f for f in ok if sc[f]["H"] <= 1.5 * best]
    T = [f for f in T if not any(g in T for g in NESTS.get(f, ()))]
    if len(T) == 1:
        return ("pick" if sc[T[0]]["S"] <= 3 else "unstable"), T
    return "tie", T


def combine(hi, al):
    if hi[0] == "pick":
        if al == hi:
            return f"{hi[1][0]}, holding to D 3.00915625"
        return f"{hi[1][0]} on D >= 3.0135; the walk's rows give {describe(al)}"
    s = describe(hi)
    return s + (f"; all rows pick {al[1][0]}, conditional on the walk's rows" if al[0] == "pick" else "")


def describe(r):
    return {"pick": f"pick {''.join(r[1])}", "tie": "tie " + "/".join(r[1]), "none": "no pick",
            "unstable": f"no pick (unstable {''.join(r[1])})"}[r[0]]


# ---------------------------------------------------------------- real rows

def load(path=CSV):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    e = np.array([float(r["D"]) - 3 for r in rows])
    return Data(e, np.array([float(r["beta_over_sqrt_e"]) for r in rows]), [int(r["M"]) for r in rows])


def walk_noise_model(d):
    """sigma_w and ell_w: the rms and the 1/e autocorrelation lag (in D) of the walk rows' residuals about their own
    line in D"""
    m = np.flatnonzero((d.e >= WALK[0] - TOL) & (d.e <= WALK[1] + TOL))
    A = np.c_[np.ones(len(m)), d.e[m] - d.e[m].mean()]
    r = d.y[m] - A @ la.lstsq(A, d.y[m], cov=False).x
    step = float(np.median(np.diff(d.e[m])))
    ac = [1.0] + [float(np.sum(r[:-k] * r[k:]) / np.sum(r * r)) for k in range(1, len(m) - 1)]
    k = next(i for i, v in enumerate(ac) if v < 1 / math.e)
    lag = (k - 1 + (ac[k - 1] - 1 / math.e) / (ac[k - 1] - ac[k])) * step
    return math.sqrt(float(np.mean(r * r))), lag, step


# ---------------------------------------------------------------- planted truth

def plant_params(form):
    """the form's parameters through the anchors: the two-parameter forms through the first and last, the
    three-parameter forms through all three; PW1's p by bisection"""
    e = np.array([a[0] for a in ANCHORS])
    y = np.array([a[1] for a in ANCHORS])
    two = [0, 2]
    if form == "PW":
        p = 0.5 + la.flog(y[2] / y[0]) / la.flog(e[2] / e[0])
        return la.solve(pred_basis(form, e[[0]], p), y[[0]]), p
    if form == "PW1":
        def g(p):
            x = la.solve(pred_basis(form, e[two], p), y[two])
            return float((pred_basis(form, e[[1]], p) @ x)[0] - y[1]), x
        a, b = 0.30, 0.70
        if g(a)[0] * g(b)[0] > 0:
            sys.exit("PW1: no p through the anchors in 0.30-0.70")
        while b - a > 1e-13:
            c = (a + b) / 2
            a, b = (c, b) if g(a)[0] * g(c)[0] > 0 else (a, c)
        return g((a + b) / 2)[1], (a + b) / 2
    k = [0, 1, 2] if NPAR[form] == 3 else two
    return la.solve(pred_basis(form, e[k], None), y[k]), None


def smooth_noise(rng, D, ell):
    """white noise on the walk's grid of 3.125e-5 in D smoothed by a Gaussian of std ell / 2 (autocorrelation 1/e at the
    lag ell), at the points D"""
    step = 3.125e-5
    g = np.arange(D.min() - 6 * ell, D.max() + 6 * ell + step / 2, step)
    n = rng.standard_normal(len(g))
    k = np.exp(-((D[:, None] - g[None, :]) ** 2) / (2 * (ell / 2) ** 2))
    return k @ n


def planted(seeds=20, plants=FORMS, cases=("clean", "het", "B1", "B2"), mutate=None, readings=("hi", "all")):
    real = load()
    sigma = sigma_est(real)
    sw, ell, _ = walk_noise_model(real)
    print(f"real rows: sigma {sigma:.3e} (rows 3.0135 <= D <= 3.2), walk sigma_w {sw:.3e}, ell_w {ell:.3e} in D")
    D = real.e + 3
    walk = np.flatnonzero(real.e < E_HI - TOL)
    bias0 = {"clean": 0.0, "het": 0.0, "B1": 3e-7, "B2": 6.2e-5}
    # the het case: each region's own scatter, the walk's rows the walk's own; a row on a boundary takes the lower
    het = np.full(len(D), sigma_est(real, HET[-1]))
    for lo, hi in reversed(HET):
        het[(real.e >= lo - TOL) & (real.e <= hi + TOL)] = sigma_est(real, (lo, hi))
    het[walk] = sigma_est(real, WALK)
    print("het noise: " + ", ".join(f"D {3 + lo:g}-{3 + hi:g} {sigma_est(real, (lo, hi)):.2e}" for lo, hi in HET) +
          f", walk {sigma_est(real, WALK):.2e} and its correlated noise")
    bias = np.array([la.fpow(2.0, (3.0155 - x) / 0.002) for x in D])
    expect = {f: f for f in ACTIVE}
    if mutate == "swap":
        expect.update(S1="LG", LG="S1")
    ok = True
    table = []
    for form in plants:
        x, p = plant_params(form)
        with np.errstate(divide="ignore"):
            truth = pred_basis(form, real.e, p) @ x
        truth[~np.isfinite(truth)] = 0.0          # LG at D 4 (L = 0), a row no fit reads
        c, a, b, _ = coeffs(dict(x=x, form=form, p=p))
        print(f"\nplant {form}: c {c:.6f} a {a:.5f}" + (f" b {b:.5f}" if not math.isnan(b) else "") +
              (f" p {p:.6f}" if p is not None else "") +
              "; " + ", ".join(f"y({3 + v:g}) {float((pred_basis(form, [v], p) @ x)[0]):.6f}" for v in E_PRED))
        for case in cases:
            tally = {}
            for seed in range(1, seeds + 1):
                rng = np.random.default_rng(1000 + seed)
                y = truth + (het if case == "het" else sigma) * rng.standard_normal(len(truth))
                cw = smooth_noise(rng, D[walk], ell)
                A = np.c_[np.ones(len(walk)), D[walk] - D[walk].mean()]
                cw = cw - A @ la.lstsq(A, cw, cov=False).x
                y[walk] += cw * (sw / math.sqrt(float(np.mean(cw * cw))))
                y = y + bias0[case] * bias
                d = Data(real.e, y, real.M)
                s_hat = sigma_est(d) / (10 if mutate == "sigma" else 1)
                sw_hat = walk_noise_model(d)[0] / (10 if mutate == "sigma" else 1)
                res = {}
                for reading in readings:
                    res[reading] = rule(score(d, reading, s_hat, sw_hat, mutate))
                    key = (reading, describe(res[reading]))
                    tally[key] = tally.get(key, 0) + 1
            for reading in readings:
                got = {k[1]: v for k, v in tally.items() if k[0] == reading}
                want = f"pick {expect[form]}"
                hit = got.get(want, 0)
                wrong = max([v for k, v in got.items() if k.startswith("pick ") and k != want] + [0])
                good = hit >= 0.9 * seeds and wrong <= 0.05 * seeds
                graded = case in ("clean", "het")
                if graded:
                    ok &= good
                tag = ("ok" if good else "FAIL") if graded else "reported"
                counts = sorted(got.items(), key=lambda kv: -kv[1])
                print(f"  {case:5s} {reading:3s}: " + ", ".join(f"{k} {v}" for k, v in counts)
                      + f"  [{tag}]")
                table.append((form, case, reading, got))
    print("\nplanted: " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


# ---------------------------------------------------------------- the real rows

def real_fit(path=CSV, out=OUT):
    d = load(path)
    sigma = sigma_est(d)
    sw, ell, _ = walk_noise_model(d)
    print(f"{len(d.e)} rows, D {3 + d.e.min():.8f}-{3 + d.e.max():.3f}; sigma {sigma:.3e}; walk sigma_w {sw:.3e}, "
          f"ell_w {ell:.3e}")
    results, rows = {}, []
    if "S1B" not in ACTIVE:
        ACTIVE.extend(POSTHOC)
    for reading in ("hi", "all", "m384"):
        sc = score(d, reading, sigma, sw)
        r = rule(sc, FORMS)
        rp = rule(sc, ACTIVE)
        results[reading] = r
        n = len(d.reading(reading))
        print(f"\nreading {reading} ({n} rows): {describe(r)}" +
              ("  [outside the registered rule: M >= 384 rows only]" if reading == "m384" else "") +
              f"; with S1B (post hoc): {describe(rp)}")
        print("  form  Q      Z      H      h per cut            S      c(0.05, 0.1, 0.2)            "
              "y(3.005)        y(3.001)")
        for form in ACTIVE:
            v = sc[form]
            cs = [coeffs(v["fits"][m])[0] for m in WINDOWS]
            f1 = v["fits"][0.1]
            c, a, b, p = coeffs(f1)
            role = (r[0] if form in r[1] else "") if form in FORMS else (f"post hoc {rp[0]}" if form in rp[1] else "")
            print(f"  {form:4s} {v['Q']:6.2f} {v['Z']:6.2f} {v['H']:6.2f}  {' '.join(f'{h:5.2f}' for h in v['h']):20s}"
                  f" {v['S']:6.2f}  {' '.join(f'{x:.5f}' for x in cs)}  "
                  f"{v['pred'][0.005]['y']:.5f}±{v['pred'][0.005]['std']:.1e}  {v['pred'][0.001]['y']:.5f}"
                  f"{'' if v['ok'] else '  inadmissible'}{'  EDGE' if v['edge'] else ''}  {role}")
            rows.append(dict(reading=reading, form=form, registered=int(reading != "m384" and form in FORMS),
                             n_rows=n, sigma=f"{sigma:.4e}", c=f"{c:.6f}",
                             a="" if math.isnan(a) else f"{a:.6f}", b="" if math.isnan(b) else f"{b:.6f}",
                             p="" if math.isnan(p) else f"{p:.6f}",
                             beta0=f"{f1['x'][0]:.6e}" if form == "S1B" else "",
                             c_e005=f"{cs[0]:.6f}", c_e01=f"{cs[1]:.6f}", c_e02=f"{cs[2]:.6f}",
                             Q=f"{v['Q']:.3f}", Z=f"{v['Z']:.3f}", H=f"{v['H']:.3f}",
                             h_cuts=" ".join(f"{h:.3f}" for h in v["h"]), S=f"{v['S']:.3f}",
                             admissible=int(v["ok"]), role=role,
                             **{f"y_{3 + ep:g}": f"{v['pred'][ep]['y']:.6f}" for ep in E_PRED},
                             **{f"y_{3 + ep:g}_win_lo": f"{v['pred'][ep]['lo']:.6f}" for ep in E_PRED},
                             **{f"y_{3 + ep:g}_win_hi": f"{v['pred'][ep]['hi']:.6f}" for ep in E_PRED},
                             **{f"y_{3 + ep:g}_noise_std": f"{v['pred'][ep]['std']:.2e}" for ep in E_PRED}))
    verdict = combine(results["hi"], results["all"])
    print(f"\nverdict: {verdict}")
    if out:
        with open(out, "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0]) + ["verdict"], lineterminator="\n")
            wr.writeheader()
            for r in rows:
                wr.writerow(dict(r, verdict=verdict))
        print("wrote", out)
    return 0


def main():
    a = [s for s in sys.argv[1:] if not s.startswith("--")]
    opts = dict(s[2:].split("=", 1) for s in sys.argv[1:] if s.startswith("--") and "=" in s)
    mutate = opts.get("mutate")
    if "--posthoc" in sys.argv:
        ACTIVE.extend(POSTHOC)
    if a and a[0] == "planted":
        plants = tuple(opts["plants"].split(",")) if "plants" in opts else tuple(ACTIVE)
        cases = tuple(opts["cases"].split(",")) if "cases" in opts else ("clean", "het", "B1", "B2")
        readings = tuple(opts["readings"].split(",")) if "readings" in opts else ("hi", "all")
        sys.exit(planted(int(opts.get("seeds", 20)), plants, cases, mutate, readings))
    elif a and a[0] == "fit":
        sys.exit(real_fit(a[1] if len(a) > 1 else CSV, opts.get("out", OUT)))
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
