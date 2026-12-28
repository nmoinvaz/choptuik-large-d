#!/usr/bin/env python3
"""Where does Delta's cut end? The nearest singularity of Delta in e = 1/(D - 2) from the large-D 1/n coefficients (#1205).

    python3 delta_end.py plants  --set A|B --seeds 1-10 --out DIR [--plants S-7,P-11] [--procs 6]
    python3 delta_end.py summary --set A|B FILE.jsonl [FILE.jsonl ...] [--json OUT]
    python3 delta_end.py real    --out DIR
    python3 delta_end.py controls --out DIR [--plants_files FILE ...]

Delta(e) = sum c_k e^k; u_k = (-1)^k c_k, so a singularity at e = -r is at x = -e = r and u_k / u_(k-1) -> 1/r. The
cut formula ends at D -7 (r 1/9), the alternatives are D -11 (1/13) and D -16.2 (1/18.2). Zero radius (resonances at
e = -1/j, piling up at 0) makes the ratios grow like k.

The estimates come from one code path for plants and rows (criteria.md of raw I1205-dh370, fixed before the first fit):
weighted least squares of a Chebyshev series in e at 384 bits (python-flint), K = 8..36, accepted when chi^2 is below its
0.99 quantile and every |r| / sigma <= 4; the readout order N of a fit is the number of orders that are stable against
K + 1 and resolved; the ratio fit and the Dlog Pade of singularity_type.py read u_1..u_N; the Domb-Sykes statistic
a_k = k r_k - (k - 1) r_(k-1) is constant for a finite radius and rises linearly in k for zero radius.
Methods: ratio method, C. Domb and M. F. Sykes, Proc. R. Soc. Lond. A 240, 214 (1957), doi:10.1098/rspa.1957.0078; Dlog
Pade, G. A. Baker, Jr. and P. Graves-Morris, Pade Approximants, 2nd ed., CUP 1996, ch. 8.

A quoted +- is named: the spread over D_min levels is the range of the levels' radii, the noise sd is a parametric
bootstrap from the fit's own covariance. Neither is an enclosure.
"""
import csv
import io
import json
import math
import multiprocessing as mpr
import os
import statistics
import subprocess
import sys
import time

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")                  # the float algebra is tiny; each worker is one thread

import mpmath as mp
import numpy as np
from flint import acb, arb, arb_mat, arb_poly, ctx
from scipy.stats import chi2 as chi2_dist

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import singularity_type as st  # noqa: E402

PINNED_BLOB = "90aeee3b71a52b64724783c2dee923ff2906d3ea"          # hp/data/delta_all.csv at main 0ba3e99b
PREC = 384
KMIN, KMAX = 8, 30
RATE = (41, 60)                  # seeds of the stated rate; 1 to 10 are the calibration
NMIN = 10                       # a level is usable when 10 orders are stable and resolved
QUANT, RMAX = 0.99, 4.0         # accepted fit: chi^2 quantile, largest |r| / sigma
ZNEST, SDFLOOR, RES = 3.0, 0.3, 0.25
BOOT = 30
GHI, GMIN = 0.2, -0.3           # drifting: g >= 0.2 and 3 sd above 0; finite: -0.3 <= g and g + 3 sd <= 0.2
KLO, NA_MIN, ASD = 6, 9, 0.10   # a_k read from k = 6, at least up to 9, while its bootstrap sd is within 10%
TOL = 0.15                      # a radius within 15% of the truth
LEVELS = {"A": [250.0, 300.0], "B": [30.0, 40.0, 50.0, 74.0, 150.0]}
SETKINDS = {"A": {"direct"}, "B": {"direct", "chain_fit", "qd", "dd"}}
MP_DPS = 60
JMAX = 200                      # resonance plants: branch points e = -1/j, j <= JMAX
C4 = 4229                       # |c_4| of the planted singular term

# plant: kind, true radius in e (None for resonances), parameter
PLANTS = {}
for _ds in (-3, -5, -7, -9, -11, -13, -16.2, -20, -30):
    PLANTS[f"S{_ds:g}"] = ("S", 1.0 / (2.0 - _ds), _ds)
PLANTS["P-11"] = ("P", 1.0 / 13.0, -11)
PLANTS["C-11"] = ("C", 1.0 / 13.0, -11)
PLANTS["R50"] = ("R", None, 0.5)
PLANTS["R80"] = ("R", None, 0.8)


def check_blob():
    if subprocess.run(["git", "-C", HERE, "cat-file", "-e", PINNED_BLOB], capture_output=True).returncode:
        raise SystemExit(f"the pinned blob {PINNED_BLOB} of hp/data/delta_all.csv is not in this clone's history")


def table_rows():
    """the rows of hp/data/delta_all.csv at the pinned blob, whatever the checked-out file holds now"""
    check_blob()
    text = subprocess.run(["git", "-C", HERE, "cat-file", "-p", PINNED_BLOB], capture_output=True, text=True, check=True).stdout
    return list(csv.DictReader(io.StringIO(text)))


class DRow(float):
    """a row's D as float64 for ordering, with the decimal string the solve ran at in .s"""

    def __new__(cls, s):
        x = super().__new__(cls, s)
        x.s = s
        return x


def exact(d):
    """the abscissa as an arb: the exact decimal of a CSV row, else the float64"""
    return arb(d.s).mid() if isinstance(d, DRow) else arb(d)


def load_set(name):
    """(D, Delta strings, sigma) of the set, sorted by D"""
    rows = []
    for r in table_rows():
        if r["kind"] not in SETKINDS[name]:
            continue
        D = DRow(r["D"])
        if name == "B" and r["kind"] == "dd" and D < 30:
            continue
        rows.append((D, r["Delta"], float(r["err"])))
    rows.sort(key=lambda x: x[0])
    return [r[0] for r in rows], [r[1] for r in rows], [r[2] for r in rows]


def chol(A):
    """lower Cholesky factor of a symmetric positive definite arb_mat (midpoints), None when a pivot is not positive"""
    n = A.nrows()
    L = [[arb(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = A[i, j].mid()
            for k in range(j):
                s -= L[i][k] * L[j][k]
            s = s.mid()
            if i == j:
                if not s > 0:
                    return None
                L[i][i] = s.sqrt().mid()
            else:
                L[i][j] = (s / L[j][j]).mid()
    return arb_mat(L)


class Level:
    """Chebyshev least squares of the rows with D >= D_min. Everything that does not depend on the data values (normal
    matrices, their inverses, the map to monomial coefficients in x = -e, the covariance and its factor) is formed once."""

    def __init__(self, D, sig, prec=PREC, kmax=KMAX):
        ctx.prec = self.prec = prec
        self.n = len(D)
        self.D, self.sig = D, sig
        self.kmax = min(kmax, self.n - 5)
        self.sig_arb = [arb(s) for s in sig]
        eps = [1 / (exact(d) - 2) for d in D]
        lo, hi = 1 / (exact(max(D)) - 2), 1 / (exact(min(D)) - 2)
        self.eps_range = (float(lo), float(hi))
        al, be = 2 / (hi - lo), -(hi + lo) / (hi - lo)
        W = []
        for e, s in zip(eps, self.sig_arb):
            x = al * e + be
            T = [arb(1), x]
            for _ in range(self.kmax - 1):
                T.append(2 * x * T[-1] - T[-2])
            W.append([t / s for t in T[:self.kmax + 1]])
        self.W = arb_mat(W)
        self.Wt = self.W.transpose()
        Nf = (self.Wt * self.W).mid()
        # T_j(al e + be) as polynomials in x = -e: T_j(-al x + be); u_k = coefficient of x^k
        px = arb_poly([be, -al])
        T = [arb_poly([1]), px]
        for _ in range(self.kmax - 1):
            T.append(2 * px * T[-1] - T[-2])
        kk = self.kmax + 1
        Cf = [[arb(0)] * kk for _ in range(kk)]
        for j in range(kk):
            cs = T[j].coeffs()
            for k, v in enumerate(cs):
                Cf[k][j] = v
        self.Ninv, self.C, self.s, self.M = {}, {}, {}, {}
        for K in range(KMIN, self.kmax + 1):
            Nk = arb_mat([[Nf[i, j] for j in range(K + 1)] for i in range(K + 1)])
            Ck = arb_mat([[Cf[k][j] for j in range(K + 1)] for k in range(K + 1)])
            try:
                Ni = Nk.inv().mid()
            except ZeroDivisionError:
                print(f"warning: normal matrix of K {K} is singular at {prec} bits", file=sys.stderr)
                continue
            cov = (Ck * Ni * Ck.transpose()).mid()
            self.Ninv[K], self.C[K] = Ni, Ck
            self.s[K] = [math.sqrt(abs(float(cov[k, k]))) for k in range(K + 1)]
            self.M[K] = chol(cov)
        self.chi_q = {K: chi2_dist.ppf(QUANT, self.n - K - 1) for K in range(KMIN, self.kmax + 1)}
        self.M.update({K: None for K in range(KMIN, self.kmax + 1) if K not in self.M})

    def fits(self, y):
        """{K: dict(ok, chi2, maxr, u)} for the values y (arb list of the rows)"""
        ctx.prec = self.prec
        yw = [v / s for v, s in zip(y, self.sig_arb)]
        ym = arb_mat([[v] for v in yw])
        g = (self.Wt * ym).mid()
        yy = sum((v * v for v in yw), arb(0))
        out = {}
        for K in range(KMIN, self.kmax + 1):
            if K not in self.Ninv:
                out[K] = dict(ok=False, chi2=float("nan"), dof=self.n - K - 1, maxr=None, u=None)
                continue
            gK = arb_mat([[g[j, 0]] for j in range(K + 1)])
            c = (self.Ninv[K] * gK).mid()
            chi2 = float(yy - sum((gK[j, 0] * c[j, 0] for j in range(K + 1)), arb(0)))
            ok, maxr = chi2 <= self.chi_q[K], None
            if ok:
                cp = arb_mat([[c[j, 0]] for j in range(K + 1)] + [[arb(0)]] * (self.kmax - K))
                r = self.W * cp - ym
                maxr = max(abs(float(v)) for v in r.entries())
                ok = maxr <= RMAX
            out[K] = dict(ok=ok, chi2=chi2, dof=self.n - K - 1, maxr=maxr, u=(self.C[K] * c).mid())
        return out

    def readout(self, fits):
        """(K, N) of the accepted fit with the most orders stable against K + 1 and resolved, ties to the smaller K"""
        ctx.prec = self.prec
        best = None
        for K in range(KMIN, self.kmax):
            p, q = fits[K], fits[K + 1]
            if not (p["ok"] and q["ok"]):
                continue
            N = 0
            for k in range(1, K + 1):
                dq = abs(float(p["u"][k, 0] - q["u"][k, 0]))
                sp, sq = self.s[K][k], self.s[K + 1][k]
                sd = max(math.sqrt(abs(sq * sq - sp * sp)), SDFLOOR * sq)
                if dq > ZNEST * sd or sq > RES * abs(float(q["u"][k, 0])):
                    break
                N = k
            if best is None or N > best[1]:
                best = (K, N)
        return best

    def draws(self, K, w):
        """noise in the monomial coefficients u_0..u_K for w, standard normal (K + 1, B): the fit's own covariance"""
        ctx.prec = self.prec
        if self.M[K] is None:
            return None
        d = self.M[K] * arb_mat([[arb(float(v)) for v in row] for row in w])
        return np.array([[float(d[i, j]) for j in range(d.ncols())] for i in range(d.nrows())])


def a_k(U, N):
    """a_k = k r_k - (k - 1) r_(k-1), r_k = u_k / u_(k-1), for k = 3..N, of each column of U (u_0..u_N down)"""
    with np.errstate(all="ignore"):
        r = U[2:N + 1] / U[1:N]                       # r_k, k = 2..N
        k = np.arange(2, N + 1)[:, None]
        return k[1:] * r[1:] - (k[1:] - 1) * r[:-1]


def drift(U, N):
    """(Na, g, a): column 0 of U is the readout fit, the others its draws. Na = the last k >= KLO whose a_k has bootstrap
    sd within ASD of |a_k| at every k from KLO. g = (mean of a_k over the upper half of k = KLO..Na - mean over the lower
    half) / the upper mean, per column; nan where the upper mean is not positive"""
    a = a_k(U, N)
    ks = np.arange(3, N + 1)
    sd = np.nanstd(a[:, 1:], axis=1, ddof=1)
    Na = KLO - 1
    for i, k in enumerate(ks):
        if k < KLO:
            continue
        if not sd[i] <= ASD * abs(a[i, 0]):
            break
        Na = k
    if Na < NA_MIN:
        return Na, None, a
    w = (ks >= KLO) & (ks <= Na)
    h = int(w.sum()) // 2
    A = a[w]
    hi, lo = A[-h:].mean(axis=0), A[:h].mean(axis=0)
    with np.errstate(all="ignore"):
        return Na, np.where(hi > 0, (hi - lo) / hi, np.nan), a


def estimate(level, fits, rng, dlog=True):
    """the record of one level: readout, drift statistic with its bootstrap sd, complex test, ratio and Dlog estimates"""
    rd = level.readout(fits)
    rec = dict(D_min=float(min(level.D)), n=level.n, usable=False, K=None, N=0, verdict="unusable")
    if rd is None:
        return rec
    K, N = rd
    rec.update(K=K, N=N, chi2dof=fits[K]["chi2"] / fits[K]["dof"], maxr=fits[K]["maxr"])
    if N < NMIN:
        return rec
    rec["usable"] = True
    u = np.array([float(fits[K]["u"][k, 0]) for k in range(N + 1)])
    rec["complex"] = bool(any(u[k] * u[k - 1] < 0 for k in range(6, N + 1)))
    d = level.draws(K + 1, rng.standard_normal((K + 2, BOOT)))      # the K + 1 covariance carries the truncation of K
    g, sg, Na = float("nan"), float("inf"), None
    if d is not None:
        Na, G, a = drift(np.concatenate([u[:, None], u[:, None] + d[:N + 1]], axis=1), N)
        rec["a_k"] = [round(float(x), 4) for x in a[:, 0]]
        if G is not None:
            gs = G[1:][np.isfinite(G[1:])]
            if np.isfinite(G[0]) and len(gs) >= BOOT * 0.8:
                g, sg = float(G[0]), float(np.std(gs, ddof=1))
    rec.update(Na=None if Na is None else int(Na), g=g, sg=sg)
    if rec["complex"]:
        rec["verdict"] = "complex"
    elif np.isfinite(g) and g >= GHI and g >= 3 * sg:
        rec["verdict"] = "drifting"
    elif np.isfinite(g) and g >= GMIN and g + 3 * sg <= GHI:
        rec["verdict"] = "finite"
    else:
        rec["verdict"] = "unresolved"
    if rec["verdict"] == "finite":
        mp.mp.dps = MP_DPS
        c = [mp.mpf(fits[K]["u"][k, 0].str(MP_DPS, radius=False)) for k in range(1, Na + 1)]
        st.K0S = range(max(5, Na // 3), Na - 2)
        rf = st.ratio_fit(c)
        if rf is not None and rf[0] > 0:
            rec.update(s=rf[0], mu=rf[1], s_spread=rf[2], mu_spread=rf[3], kind=st.kind(rf[1]), D_s=2 - 1 / rf[0])
        if dlog:
            df = st.dlog_fit(c)
            if df is not None:
                rec.update(dlog_s=df[0], dlog_mu=df[1], dlog_n=df[4])
                if rf is not None and rf[0] > 0:
                    rec["dlog_agrees"] = abs(df[0] - rf[0]) <= TOL * rf[0]
    return rec


# ---- planted truths -------------------------------------------------------------------------------------------

def plant_values(name, eps):
    """G(e) + A T(e) at the arb points eps; T has its Taylor polynomial through e^3 removed and A makes |c_4| = C4"""
    ctx.prec = PREC
    kind, r, par = PLANTS[name]
    G = [arb("1.64389").mid() + arb("10.37").mid() * e / (1 + arb("2.7").mid() * e) for e in eps]
    if kind == "S":
        r = arb(1) / (2 - arb(str(par)))
        y = [e / r for e in eps]
        T = [(1 + t).sqrt() - (1 + t / 2 - t * t / 8 + t ** 3 / 16) for t in y]
        c4 = arb(5) / 128 / r ** 4
    elif kind == "P":
        r = arb(1) / 13
        y = [e / r for e in eps]
        T = [t ** 4 / (1 + t) for t in y]
        c4 = 1 / r ** 4
    elif kind == "C":
        r = arb(1) / 13
        z0 = acb(r * arb(-0.5).mid(), r * arb(3).sqrt() / 2)            # r exp(i 2 pi / 3)
        T = [2 * ((e / z0) ** 4 / (1 - e / z0)).real for e in eps]
        c4 = abs(2 * (1 / z0 ** 4).real)
    else:
        rho = arb(str(par))
        T = []
        for e in eps:
            s = arb(0)
            for j in range(1, JMAX + 1):
                t = j * e
                s += rho ** j * ((1 + t) * (1 + t).log() - t - t * t / 2 + t ** 3 / 6)
            T.append(s)
        c4 = sum((rho ** j * arb(j) ** 4 for j in range(1, JMAX + 1)), arb(0)) / 12
    A = C4 / c4
    return [(g + A * t).mid() for g, t in zip(G, T)]


class SetData:
    """the rows of a set, its levels, and cached noise-free plant values"""

    def __init__(self, name):
        check_blob()
        self.name = name
        self.D, self.strs, self.sig = load_set(name)
        self.starts = [next(i for i, d in enumerate(self.D) if d >= m) for m in LEVELS[name]]
        self.levels = [Level(self.D[s:], self.sig[s:]) for s in self.starts]
        self.eps = [1 / (exact(d) - 2) for d in self.D]
        self.cache = {}

    def plant(self, name):
        if name not in self.cache:
            self.cache[name] = plant_values(name, self.eps)
        return self.cache[name]

    def y_plant(self, name, seed, shift=None):
        ctx.prec = PREC
        z = np.random.default_rng(seed).standard_normal(len(self.D))
        y = [v + arb(s) * arb(float(zz)) for v, s, zz in zip(self.plant(name), self.sig, z)]
        if shift is not None:
            i = min(range(len(self.D)), key=lambda i: abs(self.D[i] - shift))
            y[i] = y[i] + 30 * arb(self.sig[i])
        return y

    def y_real(self):
        ctx.prec = PREC
        return [arb(s).mid() for s in self.strs]

    def run(self, y, seed, dlog=True):
        recs = []
        for li, (lv, s0) in enumerate(zip(self.levels, self.starts)):
            rng = np.random.default_rng([seed, li])
            recs.append(estimate(lv, lv.fits(y[s0:]), rng, dlog))
        return recs


def parse_seeds(s):
    out = []
    for part in s.split(","):
        a, _, b = part.partition("-")
        out += list(range(int(a), int(b or a) + 1))
    return out


_SD = None


def _init(name):
    global _SD
    _SD = SetData(name)


def _task(t):
    plant, seed = t
    t0 = time.time()
    recs = _SD.run(_SD.y_plant(plant, seed), seed)
    return [dict(plant=plant, seed=seed, set=_SD.name, level=i, **r) for i, r in enumerate(recs)], time.time() - t0


def cmd_plants(argv):
    name = argv[argv.index("--set") + 1]
    seeds = parse_seeds(argv[argv.index("--seeds") + 1])
    out = argv[argv.index("--out") + 1]
    procs = int(argv[argv.index("--procs") + 1]) if "--procs" in argv else 6
    names = argv[argv.index("--plants") + 1].split(",") if "--plants" in argv else list(PLANTS)
    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, f"plants_{name}_{argv[argv.index('--seeds') + 1]}.jsonl")
    tasks = [(p, s) for s in seeds for p in names]
    t0 = time.time()
    with mpr.get_context("spawn").Pool(procs, _init, (name,)) as pool, open(path, "a") as fh:
        for i, (recs, dt) in enumerate(pool.imap_unordered(_task, tasks)):
            for r in recs:
                fh.write(json.dumps(r, default=lambda o: o.item()) + "\n")
            fh.flush()
            if i % 10 == 0:
                print(f"{i + 1}/{len(tasks)} tasks, last {dt:.1f} s, {time.time() - t0:.0f} s elapsed", flush=True)
    print(f"wrote {path}")
    return 0


# ---- judging and summary --------------------------------------------------------------------------------------

def identified(plant, recs, truth=None, typed=False):
    """a run (the records of its levels) identifies the plant, or the plant `truth` (the mutation controls); `typed`
    also requires the type read from the median exponent of its finite levels"""
    kind, r, _ = PLANTS[truth or plant]
    use = [x for x in recs if x["usable"]]
    if not use:
        return False
    v = {x["verdict"] for x in use}
    if kind == "C":
        return v == {"complex"}
    if kind == "R":
        return v == {"drifting"}
    if v != {"finite"} or any("s" not in x for x in use):
        return False
    if abs(statistics.median(x["s"] for x in use) - r) > TOL * r:
        return False
    return not typed or st.kind(statistics.median(x["mu"] for x in use)) == kind


def set_estimate(recs):
    """the set's verdict: the common verdict of its usable levels, median radius and spread over D_min levels"""
    use = [x for x in recs if x["usable"]]
    if not use:
        return dict(verdict="not resolved", levels=0)
    v = sorted({x["verdict"] for x in use})
    out = dict(verdict=v[0] if len(v) == 1 else "levels disagree", levels=len(use))
    fin = [x for x in use if x["verdict"] == "finite" and "s" in x]
    if len(v) == 1 and fin:
        s = [x["s"] for x in fin]
        mu = statistics.median(x["mu"] for x in fin)
        out.update(s=statistics.median(s), s_range=(min(s), max(s)), D_s=2 - 1 / statistics.median(s),
                   D_s_range=(2 - 1 / min(s), 2 - 1 / max(s)), sd=float(np.mean([x["sg"] for x in fin])),
                   mu=mu, kind=st.kind(mu))
    return out


def group(files):
    runs = {}
    for f in files:
        for line in open(f):
            r = json.loads(line)
            runs.setdefault((r["plant"], r["seed"]), {})[r["level"]] = r
    return {k: [v[i] for i in sorted(v)] for k, v in runs.items()}


def _overlap(a, b):
    return max(a[0], b[0]) <= min(a[2], b[2])


def cmd_summary(argv):
    name = argv[argv.index("--set") + 1]
    files = [a for a in argv if a.endswith(".jsonl")]
    runs = group(files)
    out = {}
    print(f"set {name}: plant | calibration seeds 1-10 identified | rate seeds {RATE[0]}-{RATE[1]} (typed: type also right) | "
          f"verdicts of the rate runs | quoted D_s (median, 5-95%)")
    for p in PLANTS:
        cal = [identified(p, r) for (q, s), r in sorted(runs.items()) if q == p and s <= 10]
        rate = [(s, identified(p, r)) for (q, s), r in sorted(runs.items()) if q == p and RATE[0] <= s <= RATE[1]]
        ests = [set_estimate(r) for (q, s), r in sorted(runs.items()) if q == p and RATE[0] <= s <= RATE[1]]
        vs = {}
        for e in ests:
            vs[e["verdict"]] = vs.get(e["verdict"], 0) + 1
        ds = [e["D_s"] for e in ests if "D_s" in e]
        band = (float(np.percentile(ds, 5)), float(np.median(ds)), float(np.percentile(ds, 95))) if ds else None
        typed = [identified(p, r, typed=True) for (q, s), r in sorted(runs.items()) if q == p and RATE[0] <= s <= RATE[1]]
        out[p] = dict(cal=f"{sum(cal)}/{len(cal)}", rate=f"{sum(v for _, v in rate)}/{len(rate)}",
                      typed=f"{sum(typed)}/{len(typed)}", verdicts=vs, D_s_band=band)
        b = f"{band[1]:.2f} ({band[0]:.2f} to {band[2]:.2f})" if band else "-"
        print(f"  {p:7s} | {out[p]['cal']:5s} | {out[p]['rate']:5s} ({out[p]['typed']}) | {vs} | {b}")
    # resolution: neighbours of the S grid whose 5-95% bands of D_s do not overlap, and their step
    grid = [p for p in PLANTS if p.startswith("S-") and out[p]["D_s_band"]]
    res = [(a, b, PLANTS[a][2] - PLANTS[b][2]) for a, b in zip(grid, grid[1:])
           if not _overlap(out[a]["D_s_band"], out[b]["D_s_band"])]
    out["resolution"] = dict(separated=[(a, b, d) for a, b, d in res],
                             smallest_step=min((d for _, _, d in res), default=None))
    print("  neighbours with disjoint bands (plant, plant, D_s step):", res)
    print("  smallest separated step:", out["resolution"]["smallest_step"])
    if "--json" in argv:
        json.dump(out, open(argv[argv.index("--json") + 1], "w"), indent=1)
    return 0


def matched(est, runs):
    """the plants whose 5-95% band of quoted D_s (the rate seeds) holds the real set's D_s, with their band"""
    out = {}
    if "D_s" not in est:
        return out
    for p in PLANTS:
        ds = [e["D_s"] for (q, s), r in runs.items() if q == p and RATE[0] <= s <= RATE[1] for e in [set_estimate(r)] if "D_s" in e]
        if len(ds) >= 10:
            lo, hi = float(np.percentile(ds, 5)), float(np.percentile(ds, 95))
            out[p] = dict(band=(lo, hi), inside=bool(min(lo, hi) <= est["D_s"] <= max(lo, hi)))
    return out


def cmd_real(argv):
    out = argv[argv.index("--out") + 1]
    os.makedirs(out, exist_ok=True)
    res = {}
    for name in ("A", "B"):
        sd = SetData(name)
        recs = sd.run(sd.y_real(), 12345)
        for r, m in zip(recs, LEVELS[name]):
            r["level_D_min"] = m
        res[name] = dict(levels=recs, verdict=set_estimate(recs))
        print(f"set {name}: {res[name]['verdict']}")
        for r in recs:
            print("  ", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
        files = [a for a in argv[argv.index("--plants_files") + 1:] if a.endswith(f"plants_{name}_{RATE[0]}-{RATE[1]}.jsonl")] \
            if "--plants_files" in argv else []
        if files:
            res[name]["matched"] = matched(res[name]["verdict"], group(files))
            print(f"  plants whose D_s band holds the real reading:",
                  [p for p, m in res[name]["matched"].items() if m["inside"]])
    json.dump(res, open(os.path.join(out, "real.json"), "w"), indent=1, default=lambda o: o.item())
    return 0


def cmd_sens(argv):
    """post hoc: the real rows of a set with its `--drop` lowest-D direct rows left out, read from the row with each D_min"""
    name = argv[argv.index("--set") + 1]
    out = argv[argv.index("--out") + 1]
    drop = int(argv[argv.index("--drop") + 1]) if "--drop" in argv else 0
    sd = SetData(name)
    y = sd.y_real()
    kinds = sorted(((float(r["D"]), r["kind"]) for r in table_rows()
                    if r["kind"] in SETKINDS[name] and not (name == "B" and r["kind"] == "dd" and float(r["D"]) < 30)),
                   key=lambda t: t[0])
    gone = set([i for i, (_, k) in enumerate(kinds) if k == "direct"][:drop])
    keep = [i for i in range(len(kinds)) if i not in gone]
    D, sig, yy = [sd.D[i] for i in keep], [sd.sig[i] for i in keep], [y[i] for i in keep]
    starts = list(range(20)) if name == "A" else [next(i for i, d in enumerate(D) if d >= m) for m in LEVELS["B"] + [200, 250, 300]]
    print(f"set {name}, dropped rows D = {[round(kinds[i][0], 2) for i in sorted(gone)]}")
    res = []
    for j in starts:
        if len(D) - j < 15:
            break
        lv = Level(D[j:], sig[j:])
        r = estimate(lv, lv.fits(yy[j:]), np.random.default_rng(12345))
        ctx.prec = PREC
        r["D_min_row"] = D[j]
        res.append(r)
        print({k: (round(float(v), 4) if isinstance(v, (float, np.floating)) else v) for k, v in r.items() if k != "a_k"})
    os.makedirs(out, exist_ok=True)
    json.dump(dict(dropped=sorted(gone), levels=res), open(os.path.join(out, f"real_sens_{name}_drop{drop}.json"), "w"),
              indent=1, default=lambda o: o.item())
    return 0


def cmd_controls(argv):
    out = argv[argv.index("--out") + 1]
    os.makedirs(out, exist_ok=True)
    fired, log = {}, {}
    sd = SetData(argv[argv.index("--set") + 1] if "--set" in argv else "A")
    y = sd.y_plant("S-11", RATE[0])
    ys = sd.y_plant("S-11", RATE[0], shift=1000.0)
    # prec: 384 bits agrees with 768 bits at every K <= KMAX; the 128-bit mutation does not (256 bits is logged only)
    i0 = sd.starts[0]

    def uerr(prec):
        lv = Level(sd.D[i0:], sd.sig[i0:], prec=prec, kmax=KMAX)
        f = lv.fits(y[i0:])
        ctx.prec = PREC
        return f, lv

    ref, lv_ref = uerr(768)
    for prec in (384, 256, 128):
        f, lv = uerr(prec)
        log[f"prec {prec}"] = max(float(abs((ref[K]["u"][k, 0] - f[K]["u"][k, 0]) / ref[K]["u"][k, 0]))
                                  for K in range(KMIN, lv.kmax + 1) if f[K]["u"] is not None for k in range(1, K + 1))
    fired["prec"] = log["prec 384"] <= 1e-10 and log["prec 128"] > 1e-6
    # shift: one row 30 sigma off must change the verdict or leave no accepted fit
    base, moved = sd.run(y, RATE[0]), sd.run(ys, RATE[0])
    log["shift"] = [(a["verdict"], b["verdict"], b["usable"]) for a, b in zip(base, moved)]
    fired["shift"] = all(b["verdict"] != a["verdict"] or not b["usable"] for a, b in zip(base, moved))
    # move and drift: judged from stored plant runs
    files = [a for a in argv[argv.index("--plants_files") + 1:] if a.endswith(".jsonl")] if "--plants_files" in argv else []
    if files:
        runs = group(files)
        s7 = [r for (q, s), r in runs.items() if q == "S-7" and s >= RATE[0]]
        r50 = [r for (q, s), r in runs.items() if q == "R50" and s >= RATE[0]]
        log["move"] = (sum(identified("S-7", r) for r in s7), sum(identified("S-7", r, truth="S-11") for r in s7), len(s7))
        log["drift"] = (sum(identified("R50", r) for r in r50), sum(identified("R50", r, truth="S-7") for r in r50), len(r50))
        fired["move"] = log["move"][2] > 0 and log["move"][1] == 0
        fired["drift"] = log["drift"][2] > 0 and log["drift"][1] == 0
    json.dump(dict(fired=fired, log=log), open(os.path.join(out, "controls.json"), "w"), indent=1, default=str)
    for k, v in fired.items():
        print(f"control {k}: {'fired' if v else 'DID NOT FIRE'}  {log.get(k, '')}")
    print(log)
    return 0 if all(fired.values()) and len(fired) == 4 else 1


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    fn = dict(plants=cmd_plants, summary=cmd_summary, real=cmd_real, controls=cmd_controls, sens=cmd_sens).get(cmd)
    sys.exit(fn(sys.argv[2:]) if fn else __doc__)
