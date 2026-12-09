#!/usr/bin/env python3
"""Taylor-disc radii of Delta(D) along the real axis, and a series in s = sqrt(D - 3) for the dip (#1233).

Criteria, written and pushed before any fit: choptuik-large-d-raw, I1233-mm5/criteria.md (43a3f553b). Every fit is `la.lstsq` (double-double
QR) on float64 matrices; the right-hand side is split into hi and lo parts (linear), so Delta's last bits survive.

    python3 taylor_discs.py plants --out RAWDIR [--seeds 11 12 13] [--plants P1 P2a P2b P2_0 scan] [--centers ...] [--mutate M]
    python3 taylor_discs.py real   --out RAWDIR
    python3 taylor_discs.py dip    --out RAWDIR [--ecc DIR]
    python3 taylor_discs.py report --out RAWDIR           pass rules on the plant records
    python3 taylor_discs.py --selftest

Domb and Sykes, Proc. R. Soc. A 240, 214 (1957): the ratio method (method A). Method B is a recurrence least squares for c_k ~ k^-g Re(C lambda^k)
written here (Prony's idea); not claimed to be Hunter-Baker's or Mercer-Roberts's.
"""
import argparse
import csv
import json
import math
import os
import subprocess
import sys
import time

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "solver", "proof"))
sys.path.insert(0, HERE)
import dd_parts  # noqa: E402
import la  # noqa: E402

mp.mp.dps = 50
CSV = os.path.join(HERE, "data", "delta_all.csv")
RAW = os.path.expanduser("~/Source/choptuik-large-d-raw")
DMAX = 67.767
CENTERS = (4, 6, 8, 10, 14, 20, 28, 40)
REQUIRED = (4, 6, 10, 20, 40)
FRAC_A = (0.30, 0.45, 0.60)
FRAC_B = (0.10, 0.20, 0.30)
FLOORS = (1e-16, 1e-15)
GS = (0.0, 0.5, 1.0, 1.5, 2.0, 2.5)
K0S = {"A": (4, 6), "B": (4, 6, 8)}
NB_MIN = 6         # B's choices that must survive: 36 choices, most of them out of range at a small window (dev seed 1)
TAU = 0.08         # A's tolerance on R / (D_j - 3): P1's bias from the branch at -16 is at most 0.051 (dev seeds 1-3, centers 10-40)
KAPPA_A = 0.0     # relative model error of the three-term ratio form, KAPPA_A r / k^3: 0 (a floor made the spread wild, plants dev seed 1)
KAPPA_B = 1.0     # relative model error of the recurrence, KAPPA_B |e| / k^2
PLANT_ID = {"P1": 1, "P2a": 2, "P2b": 3, "P2_0": 4, "dip": 5, "P3_2_1x": 6, "P3_2_10x": 7, "P3_0_1x": 8, "P3_0_10x": 9, "P4_32": 12, "P4_w": 13, "P0": 14, "P5_1x": 15, "P5_10x": 16, "dip10": 17}
PAIRS = {"P2a": mp.mpc(5, 2), "P2b": mp.mpc(20, 8)}
SCALES = (1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 1e-12)            # the scan; the plants P2a, P2b use 1e-10
DIP_A, DIP_TAU = mp.mpf("0.673"), mp.mpf("0.3")


# ---------------------------------------------------------------- data
def load_real():
    """(D float, Delta mpf, err float) of the dd rows of delta_all.csv that the criteria admit, sorted by D."""
    rows = {}
    for r in csv.DictReader(open(CSV)):
        if r["kind"] != "dd" or r["err_kind"] not in ("check", "dM", "check envelope"):
            continue
        D = float(r["D"])
        if 3.04315 <= D <= DMAX:
            assert D not in rows, f"two admitted rows at D {D}"
            rows[D] = (D, dd_parts.total(r), float(r["err"]))
    out = [rows[k] for k in sorted(rows)]
    return (np.array([o[0] for o in out]), [o[1] for o in out], np.array([o[2] for o in out]))


def sigma_of(err, floor):
    return np.maximum(err, floor)


# ---------------------------------------------------------------- plants (mp truth)
def p1(D):
    D = mp.mpf(D)
    return mp.mpf("1.6") + mp.mpf("0.12") * mp.sqrt(D - 3) + mp.mpf("0.12") * (mp.sqrt(D + 16) - mp.sqrt(19))


def pair_amp(D0, scale):
    """e such that |g(10)| = scale."""
    g10 = abs(mp.re(mp.sqrt(10 - D0) + mp.sqrt(10 - mp.conj(D0))))
    return mp.mpf(scale) / g10


def pair_g(D, D0, e):
    return e * mp.re(mp.sqrt(D - D0) + mp.sqrt(D - mp.conj(D0)))


def _p1_with(D, sq3=None, w3=1):
    """P1 with its D = 3 term replaced: sq3 given, else w3 times the square root's amplitude."""
    D = mp.mpf(D)
    t3 = sq3(D) if sq3 else w3 * mp.mpf("0.12") * mp.sqrt(D - 3)
    return mp.mpf("1.6") + t3 + mp.mpf("0.12") * (mp.sqrt(D + 16) - mp.sqrt(19))


P0_FILE = os.path.join(HERE, "data", "formula_cut_refit_ns-18.2_K56_allrows.json")
_P0 = {}


def p0_formula(D, ns=None):
    """#1206's cut formula in hp/data (K 56, all rows; Amendment 7 when #1233 ran, form P since Amendment 10): sum_k c_k T_k(2 zeta - 1), zeta = u - sqrt(u^2 - 1), u = (2 (D - 2) - (1 + n_s)) / (1 - n_s);
    n_s is the file's exact value (a decimal string of the double), or `ns` for the control. Its singularities lie on [-16.2, 3]."""
    if not _P0:
        j = json.load(open(P0_FILE))
        _P0.update(c=[mp.mpf(x) for x in j["c"]], ns=mp.mpf(j["n_s_exact"]), K=j["K"])
    n = _P0["ns"] if ns is None else mp.mpf(ns)
    u = (2 * (mp.mpf(D) - 2) - (1 + n)) / (1 - n)
    x = 2 * (u - mp.sqrt(u * u - 1)) - 1
    T0, T1, tot = mp.mpf(1), x, _P0["c"][0] + _P0["c"][1] * x
    for k in range(2, _P0["K"] + 1):
        T0, T1 = T1, 2 * x * T1 - T0
        tot += _P0["c"][k] * T1
    return tot


# post-hoc diagnostic plants (criteria sections 13 and 14): which model gives what the real data show
DIAG = {
    "P0": lambda D: p0_formula(D),
    "P5_1x": lambda D: p1(D) + mp.mpf("3.17") / mp.mpf(D),
    "P5_10x": lambda D: p1(D) + mp.mpf("31.7") / mp.mpf(D),
    "P3_2_1x": lambda D: p1(D) + mp.mpf("0.12") * mp.sqrt(mp.mpf(D) - 2),
    "P3_2_10x": lambda D: p1(D) + mp.mpf("1.2") * mp.sqrt(mp.mpf(D) - 2),
    "P3_0_1x": lambda D: p1(D) + mp.mpf("0.12") * mp.sqrt(mp.mpf(D)),
    "P3_0_10x": lambda D: p1(D) + mp.mpf("1.2") * mp.sqrt(mp.mpf(D)),
    "P4_32": lambda D: _p1_with(D, sq3=lambda x: mp.mpf("0.12") / 7 * (x - 3) ** mp.mpf("1.5")),
    "P4_w": lambda D: _p1_with(D, w3=mp.mpf("1e-3")),
}


def dip_f(D, amp=1):
    x = mp.mpf(D) - 3
    return p1(D) + amp * DIP_A * x * mp.exp(-x / DIP_TAU)


def plant_truth(name, D, scale=None, D0=None):
    if name in DIAG:
        return DIAG[name](D)
    v = p1(D)
    if name in PAIRS or name == "scan":
        e = pair_amp(D0, scale)
        v += pair_g(mp.mpf(D), D0, e)
    return v


def plant_rows(Dall, errall, name, seed, ci, scale=None, D0=None, pid=None):
    """the real rows' D and floored sigma (1e-16), the truth + N(0, sigma) noise as mpf."""
    rng = np.random.default_rng([seed, PLANT_ID.get(name, 10) if pid is None else pid, ci])
    z = rng.standard_normal(len(Dall))
    sig = sigma_of(errall, 1e-16)
    return [plant_truth(name, D, scale, D0) + mp.mpf(float(s * zz)) for D, s, zz in zip(Dall, sig, z)]


# ---------------------------------------------------------------- weighted local polynomial
class Window:
    """u (float64 abscissae), sig, y (mpf): the weighted system with hi/lo right-hand sides."""

    def __init__(self, u, y, sig, mutate="none", nmax=26):
        self.m = len(u)
        w = np.ones(self.m) if mutate == "noweights" else 1.0 / sig
        self.sig = sig
        ref = float(sorted(y)[len(y) // 2])
        self.ref = ref
        b = [(yy - ref) * mp.mpf(float(ww)) for yy, ww in zip(y, w)]
        self.hi = np.array([float(x) for x in b])
        self.lo = np.zeros(self.m) if mutate == "nohilo" else np.array([float(x - mp.mpf(float(h))) for x, h in zip(b, self.hi)])
        self.V = np.vander(u, nmax + 1, increasing=True) * w[:, None]
        self.nmax = min(nmax, self.m - 4)

    def fit(self, n):
        A = self.V[:, : n + 1]
        a = la.lstsq(A, self.hi, cov=True)
        b = la.lstsq(A, self.lo, cov=False)
        c = [mp.mpf(float(x)) + mp.mpf(float(y)) for x, y in zip(a.x, b.x)]
        c[0] += mp.mpf(self.ref)
        r = a.resid + b.resid
        H = np.einsum("ij,jk,ik->i", A, a.cov, A)
        with np.errstate(all="ignore"):
            loo = r / (1.0 - H)
        rms = float(np.sqrt(np.mean(loo ** 2))) if np.all(np.isfinite(loo)) and H.max() < 1 - 1e-9 else math.inf
        s2 = max(1.0, float(np.sum(r ** 2)) / max(1, self.m - n - 1))
        return dict(n=n, c=c, resid=r, H=H, loo=rms, var=np.diag(a.cov) * s2, cond=a.cond)

    def order(self, mutate="none", nmin=3):
        """the smallest n whose successor does not fall below 0.8 of its LOO rms (the criteria's rule); n_max under `noloo`."""
        fits, prev = {}, None
        for n in range(nmin, self.nmax + 1):
            try:
                f = self.fit(n)
            except la.IllConditioned:
                break
            fits[n] = f
            if mutate != "noloo" and prev is not None and f["loo"] > 0.8 * prev["loo"]:
                return prev["n"], fits
            prev = f
        return (max(fits) if fits else None), fits


# ---------------------------------------------------------------- ratio (A) and recurrence (B) fits
def ratio_fit(c, var, k0, K, h, kappa=KAPPA_A):
    ks = np.arange(k0, K + 1)
    cf = np.array([float(x) for x in c])
    r = cf[ks] / cf[ks - 1]
    sr = np.abs(r) * np.sqrt(var[ks] / cf[ks] ** 2 + var[ks - 1] / cf[ks - 1] ** 2 + (kappa / ks ** 3.0) ** 2)
    if len(ks) < 5 or not np.all(np.isfinite(sr)) or np.any(sr <= 0):
        return None
    X = np.stack([np.ones(len(ks)), 1.0 / ks, 1.0 / ks ** 2], 1) / sr[:, None]
    try:
        a = la.lstsq(X, r / sr, cov=False).x
    except la.IllConditioned:
        return None
    if a[0] == 0:
        return None
    return dict(R=h / abs(a[0]), alpha=float(-a[1] / a[0] - 1), side=int(np.sign(a[0])))


def prony_fit(c, var, k0, K, h, sj, kappa=KAPPA_B):
    cf = np.array([float(x) for x in c])
    ks = np.arange(k0 + 1, K)                 # equations k = k0+1 .. K-1
    if len(ks) < 4:
        return None
    best = None
    for g in GS:
        e = cf * np.arange(len(cf)).clip(1) ** g
        X = np.stack([e[ks], -e[ks - 1]], 1)
        y = e[ks + 1]
        try:
            p, q = la.lstsq(X, y, cov=False).x
            v = (ks + 1.0) ** (2 * g) * var[ks + 1] + p ** 2 * ks ** (2.0 * g) * var[ks] + q ** 2 * (ks - 1.0) ** (2 * g) * var[ks - 1]
            sg = np.sqrt(v + (kappa * np.abs(e[ks + 1]) / ks ** 2.0) ** 2)
            p, q = la.lstsq(X / sg[:, None], y / sg, cov=False).x
            rr = float(np.sqrt(np.mean(((y - X @ [p, q]) / sg) ** 2)))
        except la.IllConditioned:
            continue
        if best is None or rr < best[0]:
            best = (rr, g, p, q)
    if best is None:
        return None
    rr, g, p, q = best
    roots = np.roots([1.0, -p, q])
    lam = roots[np.argmax(np.abs(roots))]
    if abs(lam) == 0:
        return None
    u0 = 1.0 / lam
    s0 = sj + h * u0
    D0 = 3 + s0 ** 2
    if D0.imag < 0:
        D0 = D0.conjugate()
    return dict(R=h / abs(lam), alpha=g - 1.0, g=g, p=float(p), q=float(q), rr=rr, D0=[float(D0.real), float(D0.imag)], lam=[float(lam.real), float(lam.imag)])


def analyze(method, Dj, Dall, yall, errall, mutate="none"):
    """all fit choices (24) at one center for one method: list of dicts (valid or with 'why')."""
    sj = math.sqrt(Dj - 3)
    perm = None
    out = []
    for f in (FRAC_A if method == "A" else FRAC_B):
        h = f * (Dj - 3) if method == "A" else f * sj
        if method == "A":
            m = np.abs(Dall - Dj) <= h * (1 + 1e-12)
            u = np.array([float((mp.mpf(D) - Dj) / h) for D in Dall[m]])
        else:
            m = np.abs(np.sqrt(Dall - 3) - sj) <= h * (1 + 1e-12)
            u = np.array([float((mp.sqrt(mp.mpf(D) - 3) - mp.sqrt(mp.mpf(Dj) - 3)) / h) for D in Dall[m]])
        idx = np.where(m)[0]
        if idx.size and Dall[idx].max() > DMAX:
            continue
        for fl in FLOORS:
            base = dict(f=f, floor=fl, h=h, N=int(m.sum()))
            if m.sum() < 12:
                out.append(dict(base, why="rows"))
                continue
            win = Window(u, [yall[i] for i in idx], sigma_of(errall[idx], fl), mutate)
            n, fits = win.order(mutate)
            if n is None or n < 8:
                out.append(dict(base, why=f"n={n}"))
                continue
            ft = fits[n]
            c = list(ft["c"])
            if mutate == "scramble":
                if perm is None:
                    perm = np.random.default_rng(0).permutation(n + 1)
                c = [c[i] for i in np.random.default_rng(0).permutation(n + 1)]
            base.update(n=n, loo=ft["loo"])
            for k0 in K0S[method]:
                for K in (n - 1, n - 3):
                    kap = 0.0 if mutate == "nofloor" else 1.0
                    if method == "A":
                        r = ratio_fit(c, ft["var"], k0, K, h, KAPPA_A * kap)
                    else:
                        r = prony_fit(c, ft["var"], k0, K, h, sj, KAPPA_B * kap)
                    out.append(dict(base, k0=k0, K=K, **(r if r else dict(why="fit"))))
    return out


# ---------------------------------------------------------------- verdicts, circles
def med(xs):
    return float(np.median(xs))


def a_summary(choices, Dj):
    v = [c for c in choices if "R" in c]
    s = dict(n_valid=len(v))
    if len(v) < 12:
        s["verdict"] = "undetermined"
        return s
    x = np.array([c["R"] / (Dj - 3) for c in v])
    al = np.array([c["alpha"] for c in v])
    s.update(R_med=med(x) * (Dj - 3), ratio_med=med(x), ratio_min=float(x.min()), ratio_max=float(x.max()), alpha_med=med(al),
             side_neg=float(np.mean([c["side"] < 0 for c in v])), n_med=med([c["n"] for c in v]))
    if abs(med(x) - 1) <= TAU and np.all(np.abs(x - 1) <= 2 * TAU):
        s["verdict"] = "consistent"
    elif med(x) < 1 - TAU and np.mean(x < 1 - TAU) >= 2 / 3:
        s["verdict"] = "smaller"
    else:
        s["verdict"] = "undetermined"
    return s


def b_summary(choices):
    v = [c for c in choices if "D0" in c]
    s = dict(n_valid=len(v))
    if len(v) < NB_MIN:
        s["verdict"] = "undetermined"
        return s
    d = np.array([complex(*c["D0"]) for c in v])
    s.update(D0=[med(d.real), med(d.imag)], D0_re_range=[float(d.real.min()), float(d.real.max())], D0_im_range=[float(d.imag.min()), float(d.imag.max())],
             alpha_med=med([c["alpha"] for c in v]), n_med=med([c["n"] for c in v]), verdict="located")
    return s


def circles(Dj, R):
    """the pair x0 +- i y0 whose circles of radius R around the centers Dj are least-squares tangent (R^2 - D^2 = -2 x0 D + x0^2 + y0^2)."""
    Dj, R = np.asarray(Dj, float), np.asarray(R, float)
    X = np.stack([-2 * Dj, np.ones(len(Dj))], 1)
    sol = la.lstsq(X, R ** 2 - Dj ** 2, cov=False)
    x0, c = sol.x
    y2 = c - x0 ** 2
    return (float(x0), float(math.sqrt(y2)) if y2 > 0 else float("nan")), float(np.abs(sol.resid).max())


def b_claim(d0s, near=-16.0, rad=3.8, tol=0.10, need=3):
    """the largest cluster of at least `need` centers whose D0 agree within tol of their median and lie farther than rad from `near`."""
    best = None
    z = [complex(*d) for d in d0s if d is not None]
    for p in z:
        S = [q for q in z if abs(q - p) <= tol * abs(p)]
        if len(S) >= need:
            m = complex(med([q.real for q in S]), med([q.imag for q in S]))
            if abs(m - near) > rad and (best is None or len(S) > best[0]):
                best = (len(S), m)
    return None if best is None else [best[1].real, best[1].imag, best[0]]


# ---------------------------------------------------------------- plants, real run
def run_centers(label, y_of_ci, Dall, errall, centers, methods, out_path, mutate, extra):
    done = set()
    if os.path.exists(out_path):
        for line in open(out_path):
            r = json.loads(line)
            done.add((r["label"], r["center"], r["method"]))
    with open(out_path, "a") as fo:
        for ci, Dj in enumerate(centers):
            for meth in methods:
                if (label, Dj, meth) in done:
                    continue
                t0 = time.time()
                ch = analyze(meth, Dj, Dall, y_of_ci(ci), errall, mutate)
                s = a_summary(ch, Dj) if meth == "A" else b_summary(ch)
                rec = dict(label=label, center=Dj, method=meth, mutate=mutate, summary=s, choices=ch, seconds=round(time.time() - t0, 1), **extra)
                fo.write(json.dumps(rec) + "\n")
                fo.flush()
                print(f"{label} D_j {Dj} {meth}: {s.get('verdict')} {({k: (round(v, 4) if isinstance(v, float) else v) for k, v in s.items() if k not in ('verdict',)})} "
                      f"{rec['seconds']}s", flush=True)


def cmd_plants(a):
    Dall, yreal, err = load_real()
    centers = [int(c) for c in a.centers] if a.centers else list(CENTERS)
    os.makedirs(a.out, exist_ok=True)
    path = os.path.join(a.out, f"plants_{a.mutate}.jsonl")
    for pl in a.plants:
        for seed in a.seeds:
            if pl == "scan":
                if seed != a.seeds[0]:
                    continue
                for loc in ("P2a", "P2b"):
                    for sc in SCALES:
                        run_centers(f"scan_{loc}_{sc:g}_s{seed}", lambda ci, l=loc, s=seed, c=sc: plant_rows(Dall, err, "scan", s, ci, c, PAIRS[l], 20 + (loc == "P2b")),
                                    Dall, err, centers, a.methods, path, a.mutate, dict(plant="scan", seed=seed, loc=loc, scale=sc))
                continue
            if pl in PAIRS:
                f = lambda ci, p=pl, s=seed: plant_rows(Dall, err, "scan", s, ci, 1e-10, PAIRS[p], PLANT_ID[p])
            elif pl == "P2_0":
                f = lambda ci, s=seed: plant_rows(Dall, err, "scan", s, ci, 0.0, mp.mpc(5, 2), PLANT_ID["P2_0"])
            elif pl in DIAG:
                f = lambda ci, p=pl, s=seed: plant_rows(Dall, err, p, s, ci)
            else:
                f = lambda ci, s=seed: plant_rows(Dall, err, "P1", s, ci)
            run_centers(f"{pl}_s{seed}", f, Dall, err, centers, a.methods, path, a.mutate, dict(plant=pl, seed=seed))


def cmd_real(a):
    Dall, yreal, err = load_real()
    centers = [int(c) for c in a.centers] if a.centers else list(CENTERS)
    os.makedirs(a.out, exist_ok=True)
    run_centers("real", lambda ci: yreal, Dall, err, centers, a.methods, os.path.join(a.out, f"real_{a.mutate}.jsonl"), a.mutate, dict(plant="real", seed=0))


# ---------------------------------------------------------------- dip
def raw_show(path):
    return subprocess.run(["git", "-C", RAW, "show", f"origin/main:{path}"], capture_output=True, text=True, check=True).stdout


def dip_rows():
    """(D, y mpf, sigma, tag) for the dip: five rows below 3.031 and the csv's dd rows to 4.5. D 3.028 at M 384 and at M 320 (tag)."""
    rows = []
    t = list(csv.DictReader(raw_show("I1153-dh610/march/delta_tilted.csv").splitlines()))
    for D in (3.02, 3.022, 3.024, 3.026, 3.028):
        for r in t:
            if abs(float(r["D"]) - D) < 1e-9 and r["converged"] == "True" and r["kind"] == "solve":
                if D == 3.028:
                    rows.append((D, mp.mpf(r["Delta"]), float(r["sigma"]), "M320"))
                else:
                    rows.append((D, mp.mpf(r["Delta"]), float(r["sigma"]), "tilt"))
                break
        else:
            raise SystemExit(f"no converged solve row at D {D}")
    last = [json.loads(x) for x in raw_show("I1153-macm3/rn/rn384_D3.0280_M384.jsonl").splitlines() if x.strip()][-1]
    y384 = mp.mpf(float(last["Delta"])) + mp.mpf(float(last["Delta_lo"]))      # json doubles, exact
    y320 = [r for r in rows if r[0] == 3.028][0][1]
    rows.append((3.028, y384, float(abs(y384 - y320)), "M384"))
    for r in csv.DictReader(open(CSV)):
        if r["kind"] == "dd" and r["err_kind"] in ("check", "dM") and 3.04315 <= float(r["D"]) <= 4.5:
            D = float(r["D"])
            rows.append((D, dd_parts.total(r), float(r["err"]), "m384" if D <= 3.045 else "csv"))
    return sorted(rows, key=lambda r: (r[0], r[3]))


def dip_series(rows, n_choice, floor, v3028, drop6, mutate="none", fixed_n=None):
    rr = [r for r in rows if not (r[0] == 3.028 and r[3] != v3028) and not (drop6 and r[3] == "m384")]
    D = np.array([r[0] for r in rr])
    s = np.array([float(mp.sqrt(mp.mpf(d) - 3)) for d in D])
    sig = sigma_of(np.array([r[2] for r in rr]), floor)
    win = Window(s, [r[1] for r in rr], sig, mutate, nmax=20)
    n, fits = win.order(mutate)
    n = fixed_n if fixed_n is not None else n + n_choice
    if fixed_n is not None and n not in fits:
        try:
            fits[n] = win.fit(n)
        except la.IllConditioned:
            return None
    if n not in fits:
        return None
    c = fits[n]["c"]
    if mutate == "scramble":
        c = [c[i] for i in np.random.default_rng(0).permutation(n + 1)]
    return dict(n=n, n_rule=fits and (n - n_choice if fixed_n is None else None), c=c, loo=fits[n]["loo"], loo_rows=(fits[n]["resid"] / (1 - fits[n]["H"])), sig=sig, D=D, N=len(rr), cond=fits[n]["cond"])


def peak(c, first=False):
    """(D, value) of the maximum of sum c_m s^m with s in (0.3, 1.3), by the roots of the derivative polynomial; None if there is none.
    first: the local maximum of smallest s instead of the highest one (the redesign, whose window ends at s = 0.55)."""
    n = len(c) - 1
    d = [m * c[m] for m in range(n, 0, -1)]
    roots = mp.polyroots(d, maxsteps=500, extraprec=200)
    best = None
    for z in roots:
        if abs(mp.im(z)) < 1e-12 and 0.3 < mp.re(z) < 1.3:
            s = mp.re(z)
            d2 = sum(m * (m - 1) * c[m] * s ** (m - 2) for m in range(2, n + 1))
            if d2 < 0:
                v = sum(c[m] * s ** m for m in range(n + 1))
                if best is None or (s < best[2] if first else v > best[1]):
                    best = (3 + s ** 2, v, s)
    return None if best is None else (float(best[0]), float(best[1]))


def heldout(c, hold):
    """fit minus value at the held-out rows (D, y, ...): the extrapolation residuals."""
    return [float(sum(c[m] * mp.sqrt(mp.mpf(r[0]) - 3) ** m for m in range(len(c))) - r[1]) for r in hold]


def mp_loo_series(rows, nmax=18, floor=1e-16, v3028="M384", dps=80):
    """post hoc: the weighted fit sum c_m s^m by an mp QR (80 digits) on the base choice, with the exact leverage H_ii and LOO;
    one record per n. No hi/lo, no covariance of the squared system, so H is exact to the digits of the data."""
    with mp.workdps(dps):
        rr = [r for r in rows if not (r[0] == 3.028 and r[3] != v3028)]
        sig = sigma_of(np.array([r[2] for r in rr]), floor)
        s = [mp.sqrt(mp.mpf(r[0]) - 3) for r in rr]
        ref = sorted(r[1] for r in rr)[len(rr) // 2]
        out = []
        for n in range(3, min(nmax, len(rr) - 4) + 1):
            A = mp.matrix(len(rr), n + 1)
            b = mp.matrix(len(rr), 1)
            for i, r in enumerate(rr):
                w = 1 / mp.mpf(float(sig[i]))
                for j in range(n + 1):
                    A[i, j] = w * s[i] ** j
                b[i] = w * (r[1] - ref)
            Q, R = mp.qr(A, mode="skinny")
            x = mp.lu_solve(R, Q.T * b)
            res = b - A * x
            H = [sum(Q[i, j] ** 2 for j in range(n + 1)) for i in range(len(rr))]
            loo = [res[i] / (1 - H[i]) for i in range(len(rr))]
            c = [x[j] for j in range(n + 1)]
            c[0] += ref
            out.append(dict(n=n, loo_sigma=float(mp.sqrt(sum(l * l for l in loo) / len(loo))), hmax=float(max(H)), c0=float(c[0]), c1=float(c[1]),
                            peak=peak(c, True), absrms=float(mp.sqrt(sum((loo[i] * mp.mpf(float(sig[i]))) ** 2 for i in range(len(rr))) / len(rr)))))
        return out


def mp_rule(rec):
    """the registered rule on an mp LOO sequence: the smallest n whose successor is not below 0.8 of it."""
    for a_, b_ in zip(rec, rec[1:]):
        if b_["loo_sigma"] > 0.8 * a_["loo_sigma"]:
            return a_["n"]
    return rec[-1]["n"]


def dip_choices(rows, ycol=None, mutate="none", first=False, hold=None):
    out = []
    for nc in (-1, 0, 1):
        for fl in FLOORS:
            for v in ("M384", "M320"):
                for drop in (False, True):
                    r = dip_series(rows, nc, fl, v, drop, mutate)
                    if r is None:
                        continue
                    pk = peak(r["c"], first)
                    rec = dict(n=r["n"], dn=nc, floor=fl, v3028=v, drop6=drop, c0=float(r["c"][0]), c1=float(r["c"][1]), peak=pk, loo=r["loo"])
                    if hold:
                        rec["ho"] = heldout(r["c"], hold)
                    out.append(rec)
    return out


def dip_plant_rows(rows, seed, mutate, amp=1):
    sig = sigma_of(np.array([r[2] for r in rows]), 1e-16)
    z = np.random.default_rng([seed, PLANT_ID["dip"] if amp == 1 else PLANT_ID["dip10"], 0]).standard_normal(len(rows))
    return [(r[0], dip_f(r[0], amp) + mp.mpf(float(s * zz)), r[2], r[3]) for r, s, zz in zip(rows, sig, z)]


def dip_truth(amp=1, first=False):
    """F(3), and the peak of F(3 + s^2) over s in (0.3, 1.3): the highest local maximum, or the first with `first`; by a scan and bisection in mp."""
    g = lambda t: mp.diff(lambda u: dip_f(3 + u ** 2, amp), t)
    grid = [mp.mpf(0.3) + mp.mpf(i) / 200 for i in range(201)]
    gv = [g(t) for t in grid]
    roots = []
    for i in range(200):
        if gv[i] > 0 >= gv[i + 1]:
            a, b = grid[i], grid[i + 1]
            for _ in range(80):
                m = (a + b) / 2
                a, b = (m, b) if g(m) > 0 else (a, m)
            roots.append((a + b) / 2)
    if not roots:
        return float(dip_f(3, amp)), None, None
    s = roots[0] if first else max(roots, key=lambda t: dip_f(3 + t ** 2, amp))
    return float(dip_f(3, amp)), float(3 + s ** 2), float(dip_f(3 + s ** 2, amp))


def dip_orders(rows):
    """LOO rms against n at floor 1e-16, M 384 at D 3.028, all rows: sigma units and absolute (the order rule's input)."""
    rr = [r for r in rows if not (r[0] == 3.028 and r[3] != "M384")]
    s = np.array([float(mp.sqrt(mp.mpf(r[0]) - 3)) for r in rr])
    sig = sigma_of(np.array([r[2] for r in rr]), 1e-16)
    win = Window(s, [r[1] for r in rr], sig, "none", nmax=20)
    out = []
    for n in range(3, win.nmax + 1):
        try:
            f = win.fit(n)
        except la.IllConditioned:
            break
        lr = f["resid"] / (1.0 - f["H"])
        ok = np.all(np.isfinite(lr)) and f["H"].max() < 1 - 1e-9
        out.append(dict(n=n, cond=float(f["cond"]), loo_sigma=f["loo"], loo_abs=float(np.sqrt(np.mean((lr * sig) ** 2))) if ok else None,
                        fit_abs_max=float(np.max(np.abs(f["resid"] * sig))), hmax=float(f["H"].max())))
    return out


def cmd_dip(a):
    rows = dip_rows()
    os.makedirs(a.out, exist_ok=True)
    print(f"{len(rows)} rows, D {rows[0][0]} to {rows[-1][0]}")
    res = dict(rows=[(r[0], float(r[1]), r[2], r[3]) for r in rows])
    t0 = time.time()
    c3, pD, pV = dip_truth()
    res["plant_truth"] = dict(c0=c3, peak_D=pD, peak_val=pV)
    res["orders_plant11"] = dip_orders(dip_plant_rows(rows, 11, "none"))
    res["orders_real"] = dip_orders(rows)
    res["row_D"] = [float(r[0]) for r in rows]
    # post-hoc, no pass rule: the fits at fixed n, to see what the rule's stop at n = 3 hides
    fx = {}
    for lab, rr in (("plant11", dip_plant_rows(rows, 11, "none")), ("plant12", dip_plant_rows(rows, 12, "none")), ("plant13", dip_plant_rows(rows, 13, "none")), ("real", rows)):
        for n in (3, 4, 5, 6, 7, 8):
            r = dip_series(rr, 0, 1e-16, "M384", False, fixed_n=n)
            fx.setdefault(lab, {})[n] = None if r is None else dict(c0=float(r["c"][0]), peak=peak(r["c"]), loo_abs=float(np.sqrt(np.mean((r["loo_rows"] * r["sig"]) ** 2))))
    res["fixed_n"] = fx
    for mut in a.mutates:
        plants = []
        for seed in (11, 12, 13):
            ch = dip_choices(dip_plant_rows(rows, seed, mut), mutate=mut)
            plants.append(dict(seed=seed, choices=ch))
        res.setdefault("plants", {})[mut] = plants
        print(f"dip plants mutate={mut}: {time.time() - t0:.0f}s", flush=True)
    if a.real:
        res["real"] = dip_choices(rows)
        base = dip_series(rows, 0, 1e-16, "M384", False)
        res["real_base"] = dict(n=base["n"], c0=float(base["c"][0]), peak=peak(base["c"]), loo_rms=base["loo"],
                                loo_abs_rms=float(np.sqrt(np.mean((base["loo_rows"] * base["sig"]) ** 2))),
                                loo_abs_max=float(np.max(np.abs(base["loo_rows"] * base["sig"]))), loo_max_sigma=float(np.max(np.abs(base["loo_rows"]))),
                                coeffs=[mp.nstr(x, 20) for x in base["c"]], D=[float(x) for x in base["D"]])
        if a.ecc:
            sys.path.insert(0, HERE)
            import lowD_formula as lf
            X, Y = lf.table(os.path.join(a.ecc, "plots", "DeltaList.dat"))
            m = X <= 4.0 + 1e-9
            cD, _ = lf.fit("sqrt", X[m] - 3, Y[m], 8)
            res["formula"] = dict(c0=float(cD[0]), peak=peak([mp.mpf(float(x)) for x in cD]), coeffs=[float(x) for x in cD])
    json.dump(res, open(os.path.join(a.out, "dip.json"), "w"), indent=1, default=str)
    print("wrote dip.json")


# ---------------------------------------------------------------- report: pass rules on the plant records
def load_records(path):
    return [json.loads(x) for x in open(path)]


def cmd_report(a):
    recs = []
    for f in sorted(os.listdir(a.out)):
        if f.startswith("plants_") and f.endswith(".jsonl"):
            recs += load_records(os.path.join(a.out, f))
    rep = {}
    by = {}
    for r in recs:
        by.setdefault((r["mutate"], r["plant"], r.get("seed"), r.get("loc"), r.get("scale")), []).append(r)
    lines = []
    for key, rs in sorted(by.items(), key=lambda kv: str(kv[0])):
        mut, pl, seed, loc, sc = key
        A = {r["center"]: r["summary"] for r in rs if r["method"] == "A"}
        B = {r["center"]: r["summary"] for r in rs if r["method"] == "B"}
        row = dict(mutate=mut, plant=pl, seed=seed, loc=loc, scale=sc)
        if A:
            row["A_verdicts"] = {str(k): v["verdict"] for k, v in sorted(A.items())}
            row["A_ratio"] = {str(k): round(v["ratio_med"], 4) for k, v in sorted(A.items()) if "ratio_med" in v}
            sm = [(k, v["R_med"]) for k, v in A.items() if v["verdict"] == "smaller"]
            row["A_smaller"] = [k for k, _ in sm]
            if len(sm) >= 3:
                (x0, y0), rs_ = circles([k for k, _ in sm], [v for _, v in sm])
                row["A_circles"] = dict(x0=x0, y0=y0, maxres=rs_)
        if B:
            row["B_D0"] = {str(k): v.get("D0") for k, v in sorted(B.items())}
            row["B_alpha"] = {str(k): v.get("alpha_med") for k, v in sorted(B.items())}
            row["B_claim"] = b_claim([v.get("D0") for v in B.values()])
            d = [complex(*v["D0"]) for v in B.values() if v.get("D0")]
            if d:
                row["B_median"] = [med([x.real for x in d]), med([x.imag for x in d])]
        lines.append(row)
    rules = evaluate_rules(lines)
    json.dump(dict(rows=lines, rules=rules), open(os.path.join(a.out, "plants_report.json"), "w"), indent=1)
    for row in lines:
        print(json.dumps(row))
    print(json.dumps(rules, indent=1))


DL_CENTERS = (6, 10, 14, 20, 28, 40)
DL_SCALES = (1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12)


def cmd_detlimit(a):
    """A's radius on the stored P2 runs beside the expected one, min(D_j - 3, |D_j - D_pair|): the detection limit of the pair."""
    recs = load_records(os.path.join(a.out, "plants_none.jsonl"))

    def radii(label):
        out = {}
        for r in recs:
            if r["label"] == label and r["method"] == "A":
                v = [c["R"] for c in r["choices"] if "R" in c]
                if v:
                    out[r["center"]] = dict(n=len(v), R=med(v), lo=min(v), hi=max(v))
        return out

    base = {s: radii(f"P1_s{s}") for s in (11, 12, 13)}
    res = dict(centers=DL_CENTERS, P1={s: base[s] for s in base}, plants={})
    lines = ["# A's radius on P2, beside the expected one (stored runs, seed 11 unless noted)", "",
             "R = median of A's valid choices (n of 24); ratio = R / R(P1, seed 11) at the same center; expected = min(D_j - 3, |D_j - pair|) / (D_j - 3).",
             "P1 range = spread of R(P1) over the choices, as a fraction of R(P1). A drop is called clear here when the ratio is below 1 by more than",
             "that range, and lies in the expected direction. This is a reading of the numbers, not a rule.", ""]
    for loc in ("P2a", "P2b"):
        pair = PAIRS[loc]
        res["plants"][loc] = {}
        lines += [f"## {loc}: pair at {complex(pair).real:g} +- {abs(complex(pair).imag):g}i", "",
                  "| scale | " + " | ".join(f"D_j {c}: R (ratio; expected)" for c in DL_CENTERS) + " |", "|---|" + "---|" * len(DL_CENTERS)]
        for sc in DL_SCALES:
            lab = f"{loc}_s11" if sc == 1e-10 else f"scan_{loc}_{sc:g}_s11"
            rr = radii(lab)
            res["plants"][loc][f"{sc:g}"] = rr
            cells = []
            for c in DL_CENTERS:
                exp = min(c - 3, abs(complex(c) - complex(pair)))
                b = base[11].get(c)
                x = rr.get(c)
                if x is None or b is None:
                    cells.append("none")
                    continue
                cells.append(f"{x['R']:.3f} ({x['R'] / b['R']:.3f}; {exp / (c - 3):.3f}) n={x['n']}")
            lines.append(f"| {sc:g} | " + " | ".join(cells) + " |")
        lines.append("")
    lines += ["## P1 at the same centers", "", "| center | R(P1) seed 11 | range over choices | R/(D_j - 3) seeds 11, 12, 13 | n |", "|---|---|---|---|---|"]
    for c in DL_CENTERS:
        b = base[11].get(c)
        if b:
            lines.append(f"| {c} | {b['R']:.3f} | {(b['hi'] - b['lo']) / b['R']:.3f} | " +
                         ", ".join(f"{base[s][c]['R'] / (c - 3):.3f}" for s in (11, 12, 13)) + f" | {b['n']} |")
    open(os.path.join(a.out, "detlimit.md"), "w").write("\n".join(lines) + "\n")
    json.dump(res, open(os.path.join(a.out, "detlimit.json"), "w"), indent=1)
    print("\n".join(lines))


DIAG_CENTERS = (10, 14, 20, 28, 40)


def cmd_diagreport(a):
    """a.out = the diag/ folder; P1 (plants/) and the real data (real/) beside the diagnostic plants. A pooled over seeds 11-13, no verdict."""
    root = os.path.dirname(a.out.rstrip("/"))
    recs = load_records(os.path.join(a.out, "plants_none.jsonl"))
    p1recs = [r for r in load_records(os.path.join(root, "plants", "plants_none.jsonl")) if r["plant"] == "P1"]
    real = load_records(os.path.join(root, "real", "real_none.jsonl"))
    models = [("P1", p1recs)] + [(n, [r for r in recs if r["plant"] == n]) for n in DIAG if any(r["plant"] == n for r in recs)] + [("real data", real)]

    def acell(rs, Dj):
        ch = [c for r in rs if r["center"] == Dj and r["method"] == "A" for c in r["choices"] if "R" in c]
        if not ch:
            return "-"
        x = np.array([c["R"] / (Dj - 3) for c in ch])
        return f"{med(x):.3f} ({x.min():.2f}-{x.max():.2f}), {np.mean([c['side'] < 0 for c in ch]):.1f}, {med([c['alpha'] for c in ch]):.2f}"

    def bcell(rs, Dj):
        ch = [c for r in rs if r["center"] == Dj and r["method"] == "B" for c in r["choices"] if "D0" in c]
        nB = sum(1 for r in rs if r["center"] == Dj and r["method"] == "B")
        if not ch:
            return "none"
        d = np.array([complex(*c["D0"]) for c in ch])
        return f"{med(d.real):.2f} + {abs(med(d.imag)):.2f}i ({len(ch)}/{36 * nB})"

    L = ["# Diagnostic plants P3 and P4: made after seeing the real output; no pass rule, no verdict", "",
         "A: median R/(D_j - 3) over the valid choices of seeds 11-13 (min-max over choices), fraction of choices with the dominant side negative, median alpha.", "",
         "| model | " + " | ".join(f"A D_j={c}" for c in DIAG_CENTERS[2:]) + " |", "|---|---|---|---|"]
    for n, rs in models:
        L.append(f"| {n} | " + " | ".join(acell(rs, c) for c in DIAG_CENTERS[2:]) + " |")
    L += ["", "B: median D_0 over the valid choices (valid choices of 36 per seed and center, pooled over seeds).", "",
          "| model | " + " | ".join(f"B D_j={c}" for c in DIAG_CENTERS) + " |", "|---|" + "---|" * len(DIAG_CENTERS)]
    for n, rs in models:
        L.append(f"| {n} | " + " | ".join(bcell(rs, c) for c in DIAG_CENTERS) + " |")
    open(os.path.join(a.out, "diag_summary.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def cmd_dipreport(a):
    """a.out = the dip/ folder: the registered pass items of the dip plant, the real spread, and the fixed-n fits beside them."""
    r = json.load(open(os.path.join(a.out, "dip.json")))
    tr = r["plant_truth"]
    f = lambda lo, hi: f"{lo:.6g} to {hi:.6g}"
    L = ["# Dip: plant pass items (criteria section 8), as registered", "",
         f"Truth: c0 {tr['c0']:.6g}, peak D {tr['peak_D']:.6g}, peak value {tr['peak_val']:.7g}. A truth is inside when it lies in the min-max over the 24 choices of every seed.", "",
         "| run | choices | n | c0 range | c0 inside | peak D range | inside | peak value range | inside | LOO rms in sigma, median | at most 2 |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for mut, pl in r["plants"].items():
        ch = [c for p in pl for c in p["choices"]]
        c0 = [c["c0"] for c in ch]
        pk = [c["peak"] for c in ch if c["peak"]]
        lo = med([c["loo"] for c in ch])
        pd_ = f(min(x[0] for x in pk), max(x[0] for x in pk)) if pk else "no peak"
        pv = f(min(x[1] for x in pk), max(x[1] for x in pk)) if pk else "no peak"
        ins = lambda v, xs: bool(xs) and min(xs) <= v <= max(xs)
        L.append(f"| {mut} | {len(ch)} | {sorted({c['n'] for c in ch})} | {f(min(c0), max(c0))} | {ins(tr['c0'], c0)} | {pd_} | {ins(tr['peak_D'], [x[0] for x in pk])} | {pv} | "
                 f"{ins(tr['peak_val'], [x[1] for x in pk])} | {lo:.3g} | {lo <= 2} |")
    ch = r["real"]
    pk = [c["peak"] for c in ch if c["peak"]]
    b = r["real_base"]
    L += ["", "# Dip: the real rows, as registered (spread over the choices: n-1, n, n+1 of the rule, floor, D 3.028 at M 320 or 384, with or without the six M 384 rows)", "",
          f"- rows {len(r['row_D'])}, D {r['row_D'][0]} to {r['row_D'][-1]}; n chosen by the rule: {sorted({c['n'] for c in ch})}",
          f"- LOO at the rule's n ({b['n']}), floor 1e-16, M 384: rms {b['loo_rms']:.3g} sigma, absolute rms {b['loo_abs_rms']:.3g}, max {b['loo_abs_max']:.3g} (max {b['loo_max_sigma']:.3g} sigma)",
          f"- c0 {f(min(c['c0'] for c in ch), max(c['c0'] for c in ch))}; peak D {f(min(x[0] for x in pk), max(x[0] for x in pk))}; peak value {f(min(x[1] for x in pk), max(x[1] for x in pk))}",
          f"- degree-8 polynomial in sqrt(D - 3) of lowD_formula.py on Ecker's table to D = 4: c0 {r['formula']['c0']:.6g}, peak D {r['formula']['peak'][0]:.6g}, peak value {r['formula']['peak'][1]:.7g}",
          "", "# Post-hoc: fits at fixed n (no pass rule; floor 1e-16, M 384, all rows). The three plant seeds agree to every digit: model error, not noise, sets these.", "",
          "| n | cond | plant c0 | plant peak D | plant peak value | plant LOO abs rms | real c0 | real peak D | real peak value | real LOO abs rms | real LOO rms in sigma |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for n in (3, 4, 5, 6, 7, 8):
        pp, rr = r["fixed_n"]["plant11"][str(n)], r["fixed_n"]["real"][str(n)]
        o = next(x for x in r["orders_real"] if x["n"] == n)
        fm = lambda v: ("%.6g, %.7g" % tuple(v["peak"])).split(", ") if v["peak"] else ["-", "-"]
        L.append(f"| {n} | {o['cond']:.1e} | {pp['c0']:.5f} | {fm(pp)[0]} | {fm(pp)[1]} | {pp['loo_abs']:.2e} | {rr['c0']:.5f} | {fm(rr)[0]} | {fm(rr)[1]} | {rr['loo_abs']:.2e} | {o['loo_sigma']:.2e} |")
    L += ["", "The leverage H_ii of the weighted fit exceeds 1 from n = 9 (cond 2e9): `la`'s covariance is not accurate enough there for the LOO formula, so the LOO rms is inf (max H_ii in dip.json, orders_*)."]
    open(os.path.join(a.out, "dip_summary.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def cmd_p0check(a):
    """the evaluator of P0 against the real rows: max |formula - Delta| over sigma (the floored sigma of the fits, and the files' own err), and the same
    with n_s = -17 in place of -18.2 (a control, which must be far worse). a.out = the diag/ folder."""
    Dall, yreal, err = load_real()
    sig = sigma_of(err, 1e-16)
    out = {}
    for lab, ns in (("n_s exact", None), ("n_s -17 (control)", -17)):
        r = np.array([float(p0_formula(D, ns) - y) for D, y in zip(Dall, yreal)])
        out[lab] = dict(rows=len(r), max_abs=float(np.abs(r).max()), max_over_sigma_floored=float(np.max(np.abs(r) / sig)),
                        max_over_err=float(np.max(np.abs(r) / np.maximum(err, 1e-30))), rms_over_sigma_floored=float(np.sqrt(np.mean((r / sig) ** 2))),
                        worst_D=float(Dall[int(np.argmax(np.abs(r) / sig))]))
    r = np.array([float(p0_formula(D) - y) for D, y in zip(Dall, yreal)])
    out["below_8"] = [dict(D=float(D), abs_r=float(abs(x)), err=float(e), r_over_err=float(abs(x) / e) if e > 0 else None) for D, x, e in zip(Dall, r, err) if D < 8]
    os.makedirs(a.out, exist_ok=True)
    json.dump(out, open(os.path.join(a.out, "p0_check.json"), "w"), indent=1)
    b8 = out["below_8"]
    L = ["# P0's formula (K 56) against the stored rows below D 8: the gap as a ratio to each row's own `err` (delta_all.csv)", "",
         "| D band | rows | max abs gap | median gap / err | max gap / err | rows with gap > err |", "|---|---|---|---|---|---|"]
    for lo, hi in ((3, 3.1), (3.1, 3.5), (3.5, 4), (4, 6), (6, 8)):
        x = [q for q in b8 if lo <= q["D"] < hi]
        if x:
            ra = [q["r_over_err"] for q in x]
            L.append(f"| {lo} to {hi} | {len(x)} | {max(q['abs_r'] for q in x):.3g} | {med(ra):.3g} | {max(ra):.3g} | {sum(v > 1 for v in ra)} |")
    L += ["", "| D | abs gap | err | gap / err |", "|---|---|---|---|"] + [f"| {q['D']:.6g} | {q['abs_r']:.3g} | {q['err']:.3g} | {q['r_over_err']:.3g} |" for q in sorted(b8, key=lambda q: -q["r_over_err"])]
    open(os.path.join(a.out, "p0_below8.md"), "w").write("\n".join(L) + "\n")
    for k, v in out.items():
        if isinstance(v, dict):
            print(k, {x: (round(y, 4) if isinstance(y, float) and y > 1e-3 else y) for x, y in v.items()})
    print("\n".join(L[:9]))


def cmd_dip2(a):
    """the dip redesign (criteria section 15): the window D <= a.dmax, the first local maximum, the rows beyond the window held out."""
    rows = dip_rows()
    os.makedirs(a.out, exist_ok=True)
    cut = lambda rr: [r for r in rr if r[0] <= a.dmax + 1e-9]
    hold = lambda rr: [r for r in rr if r[0] > a.dmax + 1e-9]
    fit, ho = cut(rows), hold(rows)
    print(f"{len(fit)} rows in the window, D {fit[0][0]} to {fit[-1][0]}; {len(ho)} held out", flush=True)
    res = dict(dmax=a.dmax, rows=[(r[0], float(r[1]), r[2], r[3]) for r in fit], held=[(r[0], float(r[1]), r[2], r[3]) for r in ho], plants={}, truth={})
    for amp in a.amps:
        res["truth"][str(amp)] = dict(zip(("c0", "peak_D", "peak_val"), dip_truth(amp, first=True)), c1=0.12)  # odd powers of s: only P1's 0.12 s
        for mut in a.mutates:
            lst = []
            for seed in (11, 12, 13):
                pr = dip_plant_rows(rows, seed, mut, amp)
                lst.append(dict(seed=seed, choices=dip_choices(cut(pr), mutate=mut, first=True, hold=hold(pr))))
            res["plants"][f"{mut}|{amp}"] = lst
            print(f"dip2 plant amp {amp} mutate={mut} done", flush=True)
        pr = dip_plant_rows(rows, 11, "none", amp)
        res.setdefault("orders_plant11", {})[str(amp)] = dip_orders(cut(pr))
    res["orders_real"] = dip_orders(fit)

    def rule_rows(rr):
        q = dip_series(rr, 0, 1e-16, "M384", False)
        return dict(n=q["n"], rows=[(float(d), float(l), float(l * sg), float(sg)) for d, l, sg in zip(q["D"], q["loo_rows"], q["sig"])])
    if a.mp:
        res["mp_loo"] = {lab: mp_loo_series(rr_) for lab, rr_ in (("plant11", cut(dip_plant_rows(rows, 11, "none", 1))), ("plant12", cut(dip_plant_rows(rows, 12, "none", 1))),
                                                                 ("plant13", cut(dip_plant_rows(rows, 13, "none", 1))), ("real", fit))}
    if a.mp:
        # planted truth for the statistic itself: an exact degree-8 polynomial in s on the same rows and sigma
        pc = [mp.mpf(x) for x in ("1.6", "0.12", "0.5", "-0.3", "0.2", "-0.1", "0.05", "-0.02", "0.01")]
        zz = np.random.default_rng([11, 18, 0]).standard_normal(len(fit))
        sg = sigma_of(np.array([r[2] for r in fit]), 1e-16)
        poly = [(r[0], sum(pc[m] * mp.sqrt(mp.mpf(r[0]) - 3) ** m for m in range(9)) + mp.mpf(float(g * z)), r[2], r[3]) for r, g, z in zip(fit, sg, zz)]
        res["mp_loo"]["poly8"] = mp_loo_series(poly)
    res["rule_rows"] = dict(plant11=rule_rows(cut(dip_plant_rows(rows, 11, "none", 1))), real=rule_rows(fit))
    if a.real:
        res["real"] = dip_choices(fit, first=True, hold=ho)
        if a.ecc:
            sys.path.insert(0, HERE)
            import lowD_formula as lf
            X, Y = lf.table(os.path.join(a.ecc, "plots", "DeltaList.dat"))
            m = X <= 4.0 + 1e-9
            cD, _ = lf.fit("sqrt", X[m] - 3, Y[m], 8)
            res["formula"] = dict(c0=float(cD[0]), c1=float(cD[1]), peak=peak([mp.mpf(float(x)) for x in cD]), coeffs=[float(x) for x in cD])
    json.dump(res, open(os.path.join(a.out, "dip2.json"), "w"), indent=1, default=str)
    print("wrote dip2.json")


def cmd_dip2report(a):
    r = json.load(open(os.path.join(a.out, "dip2.json")))
    f = lambda xs: (lambda v: f"{min(v):.6g} to {max(v):.6g}")(list(xs))
    L = [f"# Dip redesign (criteria section 15): window D {r['rows'][0][0]} to {r['dmax']} ({len(r['rows'])} rows), {len(r['held'])} rows held out", ""]
    L += ["## Plants. Pass items, per seed: c0 and c1 truths inside the min-max of the 24 choices, and the LOO rms (sigma units) at most 2; peak columns are reported, not pass items", "",
          "| run | seed | n | c0 truth | c0 range | in | c1 truth | c1 range | in | LOO rms range | at most 2 | peak D truth | peak D range | peak value truth | range | PASS |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    ins = lambda v, xs: v is not None and bool(xs) and min(xs) <= v <= max(xs)
    for key, pl in r["plants"].items():
        mut, amp = key.split("|")
        tr = r["truth"][amp]
        for p in pl:
            ch = p["choices"]
            pk = [c["peak"] for c in ch if c["peak"]]
            lo = [c["loo"] for c in ch]
            i0, i1, il = ins(tr["c0"], [c["c0"] for c in ch]), ins(tr["c1"], [c["c1"] for c in ch]), med(lo) <= 2
            L.append(f"| {mut} | {p['seed']} | {sorted({c['n'] for c in ch})} | {tr['c0']:.6g} | {f([c['c0'] for c in ch])} | {i0} | {tr['c1']:.6g} | {f([c['c1'] for c in ch])} | {i1} | "
                     f"{f(lo)} | {il} | {tr['peak_D']:.6g} | {f([x[0] for x in pk]) if pk else 'no peak'} | {tr['peak_val']:.7g} | {f([x[1] for x in pk]) if pk else 'no peak'} | {i0 and i1 and il} |")
    L += ["", "## Held-out rows: fit minus Delta, over the choices of the unmutated plants (seed 11) and of the real rows", "",
          "| D | plant residual range (24 choices, seed 11) | real residual range (24 choices) |", "|---|---|---|"]
    plan = r["plants"]["none|1"][0]["choices"]
    for i, h in enumerate(r["held"]):
        cells = [f(c_["ho"][i] for c_ in plan), f([c_["ho"][i] for c_ in r["real"]]) if "real" in r else "-"]
        L.append(f"| {h[0]} | " + " | ".join(cells) + " |")
    if "real" in r:
        ch = r["real"]
        pk = [c["peak"] for c in ch if c["peak"]]
        L += ["", "## Real rows", "", f"- n chosen {sorted({c['n'] for c in ch})}; c0 {f([c['c0'] for c in ch])}; c1 {f([c['c1'] for c in ch])}; peak D {f([x[0] for x in pk]) if pk else 'none'}; "
              f"peak value {f([x[1] for x in pk]) if pk else 'none'} ({len(pk)} of {len(ch)} choices have a peak)"]
        if "formula" in r:
            L.append(f"- Ecker's table, degree 8 in sqrt(D - 3), D <= 4: c0 {r['formula']['c0']:.6g}, c1 {r['formula']['c1']:.6g}, peak D {r['formula']['peak'][0]:.6g}, value {r['formula']['peak'][1]:.7g}")
    L += ["", "## Post hoc, no verdict: LOO against n (sigma units, absolute), unmutated plant seed 11 and real", "", "| n | plant cond | plant LOO sigma | plant LOO abs | plant hmax | real LOO sigma | real LOO abs | real hmax |", "|---|---|---|---|---|---|---|---|"]
    g = lambda v, fmt: "-" if v is None else format(v, fmt)
    po = {o["n"]: o for o in r["orders_plant11"]["1"]}
    for o in r["orders_real"]:
        q = po.get(o["n"])
        L.append(f"| {o['n']} | {g(q and q['cond'], '.1e')} | {g(q and q['loo_sigma'], '.3g')} | {g(q and q['loo_abs'], '.3g')} | {g(q and q['hmax'], '.6g')} | "
                 f"{o['loo_sigma']:.3g} | {g(o['loo_abs'], '.3g')} | {o['hmax']:.6g} |")
    if "mp_loo" in r:
        L += ["", "## Post hoc, no verdict: the same fit by an exact mp QR (80 digits), base choice (floor 1e-16, M 384, all rows), against n", "",
              f"Truths of the plant: c0 {r['truth']['1']['c0']}, c1 {r['truth']['1']['c1']}, peak D {r['truth']['1']['peak_D']:.6g}, peak value {r['truth']['1']['peak_val']:.7g}. The registered rule applied to this LOO: " +
              ", ".join(f"{lab} n = {mp_rule(v)}" for lab, v in r["mp_loo"].items()) + ".", ""]
        L += ["`poly8` is a planted truth for the statistic: an exact degree-8 polynomial in s (coefficients 1.6, 0.12, 0.5, -0.3, 0.2, -0.1, 0.05, -0.02, 0.01), the window's rows and sigma, noise N(0, sigma), stream `[11, 18, 0]`. If the LOO rms in sigma units cannot reach 2 there at n = 8, the pass item cannot be met by any model on these rows.", ""]
        for lab, v in r["mp_loo"].items():
            L += [f"{lab}:", "", "| n | LOO rms sigma | LOO rms abs | hmax | c0 | c1 | peak D | peak value |", "|---|---|---|---|---|---|---|---|"]
            for q in v:
                pk = q["peak"]
                L.append(f"| {q['n']} | {q['loo_sigma']:.3g} | {q['absrms']:.3g} | {q['hmax']:.9g} | {q['c0']:.8g} | {q['c1']:.6g} | {pk[0] if pk else '-'} | {pk[1] if pk else '-'} |")
            L.append("")
    L += ["", "## Post hoc, no verdict: the five rows of largest |LOO| in sigma units, at the rule's n with the base choice (floor 1e-16, M 384, all rows)", ""]
    for lab in ("plant11", "real"):
        rr = r["rule_rows"][lab]
        top = sorted(rr["rows"], key=lambda x: -abs(x[1]))[:5]
        L += [f"{lab} (n = {rr['n']}):", "", "| D | sigma | LOO in sigma | LOO abs |", "|---|---|---|---|"]
        L += [f"| {x[0]} | {x[3]:.2e} | {x[1]:.3g} | {x[2]:.3g} |" for x in top] + [""]
    open(os.path.join(a.out, "dip2_summary.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def cmd_realreport(a):
    """real A and B results (a = --out of the real run, with plants/ beside it) next to P1's A at the same centers."""
    real = load_records(os.path.join(a.out, "real_none.jsonl"))
    p1r = {r["center"]: r["summary"] for r in load_records(os.path.join(os.path.dirname(a.out.rstrip("/")), "plants", "plants_none.jsonl"))
           if r["label"] == "P1_s11" and r["method"] == "A"}
    L = ["# Real data: A (radius) and B (location, no verdict: rule 2 failed as registered)", "",
         "| D_j | A verdict | n | R | R/(D_j - 3) (choice range) | P1 ratio | alpha | side<0 | B: D_0 (re range; im range), n of 36 |", "|---|---|---|---|---|---|---|---|---|"]
    for Dj in CENTERS:
        A = next(r["summary"] for r in real if r["center"] == Dj and r["method"] == "A")
        B = next(r["summary"] for r in real if r["center"] == Dj and r["method"] == "B")
        pr = p1r.get(Dj, {}).get("ratio_med")
        if "R_med" in A:
            ac = (f"{A['verdict']} | {A['n_valid']} | {A['R_med']:.3f} | {A['ratio_med']:.3f} ({A['ratio_min']:.3f}-{A['ratio_max']:.3f}) | "
                  f"{pr:.3f} | {A['alpha_med']:.2f} | {A['side_neg']:.2f}" if pr else "")
        else:
            ac = f"{A['verdict']} | {A['n_valid']} | - | - | " + (f"{pr:.3f}" if pr else "-") + " | - | -"
        if "D0" in B:
            bc = (f"{B['D0'][0]:.3f} + {B['D0'][1]:.3f}i ({B['D0_re_range'][0]:.2f} to {B['D0_re_range'][1]:.2f}; "
                  f"{B['D0_im_range'][0]:.2f} to {B['D0_im_range'][1]:.2f}), {B['n_valid']}")
        else:
            bc = f"undetermined, {B['n_valid']}"
        L.append(f"| {Dj} | {ac} | {bc} |")
    open(os.path.join(a.out, "real_summary.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def near(claim, D0, tol=0.10):
    return claim is not None and abs(complex(claim[0], claim[1]) - complex(D0)) <= tol * abs(complex(D0))


def evaluate_rules(rows):
    """Pass rules 1-4 of criteria.md (as amended) on the report rows; the official seeds are 11, 12, 13."""
    off = [r for r in rows if r["mutate"] == "none" and r["seed"] in (11, 12, 13)]
    R = {}
    p1 = [r for r in off if r["plant"] == "P1"]
    cons = [c for c in ("4", "6", "8", "10", "14", "20", "28", "40") if p1 and all(r["A_verdicts"].get(c) == "consistent" for r in p1)]
    R["rule1_P1_A_consistent_centers"] = cons
    R["rule1_pass"] = len(p1) == 3 and len(cons) >= 5
    ok2 = []
    for r in p1:
        d = {c: r["B_D0"].get(c) for c in ("10", "14", "20")}
        ok2.append(r["B_claim"] is None and all(v is not None and abs(complex(*v) + 16) <= 3.8 for v in d.values()))
    R["rule2_P1_B_pass"] = len(p1) == 3 and all(ok2)
    for pl, D0 in (("P2a", 5 + 2j), ("P2b", 20 + 8j)):
        rr = [r for r in off if r["plant"] == pl]
        R[f"rule3_{pl}_1e-10_B_located"] = [near(r["B_claim"], D0) for r in rr]
        R[f"rule3_{pl}_1e-10_A_located"] = [r.get("A_circles") is not None and abs(complex(r["A_circles"]["x0"], r["A_circles"]["y0"]) - D0) <= 0.1 * abs(D0) for r in rr]
    z = [r for r in off if r["plant"] == "P2_0"]
    R["rule4_P2_0_pass"] = len(z) == 3 and all(r["B_claim"] is None and r.get("A_circles") is None and not r.get("A_smaller") for r in z)
    scan = {}
    for r in rows:
        if r["plant"] == "scan" and r["mutate"] == "none":
            D0 = 5 + 2j if r["loc"] == "P2a" else 20 + 8j
            scan.setdefault(r["loc"], {})[r["scale"]] = dict(A=r.get("A_circles") is not None and abs(complex(r["A_circles"]["x0"], r["A_circles"]["y0"]) - D0) <= 0.1 * abs(D0),
                                                              B=near(r["B_claim"], D0), A_smaller=r.get("A_smaller"), B_claim=r["B_claim"])
    R["scan"] = {k: {str(sc): v for sc, v in sorted(d.items(), reverse=True)} for k, d in scan.items()}
    for mut in ("scramble", "noweights", "noloo", "nohilo", "nofloor"):
        m = [r for r in rows if r["mutate"] == mut and r["plant"] == "P1"]
        if m:
            R[f"mutate_{mut}_P1_A_verdicts"] = m[0]["A_verdicts"]
            R[f"mutate_{mut}_P1_A_ratio"] = m[0]["A_ratio"]
            R[f"mutate_{mut}_breaks_P1"] = [c for c, v in m[0]["A_verdicts"].items() if v != "consistent" and c in cons]
    return R


# ---------------------------------------------------------------- selftest
def selftest():
    ok = True

    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(("ok   " if cond else "FAIL ") + name, flush=True)

    # circles: a known pair, then one radius moved by 20%
    x0, y0 = 5.0, 2.0
    Dj = np.array([4.0, 6.0, 8.0, 10.0])
    R = np.sqrt((Dj - x0) ** 2 + y0 ** 2)
    (a, b), res0 = circles(Dj, R)
    check(f"circles recover x0 + i y0 of a planted pair (residual {res0:.1e})", abs(a - x0) < 1e-9 and abs(b - y0) < 1e-9 and res0 < 1e-9)
    R2 = R.copy()
    R2[1] *= 1.2
    (a2, b2), res2 = circles(Dj, R2)
    check(f"circles with one radius moved by 20% leave a residual of 0.1 or more (control; residual {res2:.2f})", res2 > 0.1)
    # the LOO rule on an exact degree 9 polynomial with noise
    rng = np.random.default_rng(3)
    u = np.linspace(-1, 1, 60)
    ytrue = [sum(mp.mpf(float(k + 1)) / (k + 2) * mp.mpf(float(x)) ** k for k in range(10)) for x in u]
    sig = np.full(60, 1e-12)
    y = [t + mp.mpf(float(1e-12 * z)) for t, z in zip(ytrue, rng.standard_normal(60))]
    n, _ = Window(u, y, sig).order()
    check(f"LOO rule picks n within 1 of 9 on a planted degree-9 polynomial (n = {n})", n is not None and abs(n - 9) <= 1)
    n2, _ = Window(u, y, sig).order("noloo")
    check(f"`noloo` takes n_max instead (n = {n2})", n2 > n)
    # hi/lo: an exact cubic at sigma 1e-18. The float64 right-hand side is rounded to tens of sigma; the returned coefficients are
    # float64 as well, so the split cuts the misfit by a factor of about 3 and not to zero.
    uu = np.linspace(-1, 1, 40)
    ct = [mp.mpf(2), mp.mpf("0.3"), mp.mpf("0.1"), mp.mpf("0.03")]
    yy = [sum(c * mp.mpf(float(x)) ** k for k, c in enumerate(ct)) for x in uu]
    s1 = np.full(40, 1e-18)

    def misfit(mut):
        c = Window(uu, yy, s1, mut).fit(3)["c"]
        return float(max(abs(sum(cc * mp.mpf(float(x)) ** k for k, cc in enumerate(c)) - y) for x, y in zip(uu, yy)) / 1e-18)

    e_hl, e_no = misfit("none"), misfit("nohilo")
    check(f"hi/lo: misfit of an exact cubic {e_hl:.1f} sigma, {e_no:.1f} sigma with `nohilo` (control: at least 2 times larger)", e_no > 2 * e_hl)
    # weights: rows of sigma 1e-16 and rows of sigma 1e-9 that carry noise of that size
    rng2 = np.random.default_rng(7)
    sg = np.where(np.arange(40) % 2 == 0, 1e-16, 1e-9)
    yn = [t + mp.mpf(float(sd * z)) for t, sd, z in zip(yy, sg, rng2.standard_normal(40))]
    e_w = max(abs(a - b) for a, b in zip(Window(uu, yn, sg).fit(3)["c"], ct))
    e_u = max(abs(a - b) for a, b in zip(Window(uu, yn, sg, "noweights").fit(3)["c"], ct))
    check(f"weights: a mixed-sigma window is recovered to {float(e_w):.1e} weighted, {float(e_u):.1e} with `noweights` (control)", e_w < 1e-14 and e_u > 100 * e_w)
    # P1 under A and B at two centers, then the two mutations
    Dall, yreal, err = load_real()
    ys = plant_rows(Dall, err, "P1", 11, 0)
    for mut, want in (("none", True), ("scramble", False)):
        got = []
        for Dj in (10, 20):
            sm = a_summary(analyze("A", Dj, Dall, ys, err, mut), Dj)
            got.append(sm["verdict"] == "consistent")
        check(f"P1 under A, mutate={mut}: consistent at both centers is {want} {got}", all(got) == want)
    got = [a_summary(analyze("A", Dj, Dall, ys, err, "noweights"), Dj)["verdict"] for Dj in (10, 20)]
    print(f"note P1 under A, mutate=noweights: {got} (sigma is the 1e-16 floor on every row at D >= 8, so the weights are uniform there; not a pass condition)")
    print("selftest", "passed" if ok else "FAILED")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", nargs="?", choices=["plants", "real", "dip", "report", "detlimit", "realreport", "diagreport", "dipreport", "p0check", "dip2", "dip2report"])
    ap.add_argument("--out")
    ap.add_argument("--seeds", nargs="+", type=int, default=[11, 12, 13])
    ap.add_argument("--plants", nargs="+", default=["P1", "P2a", "P2b", "P2_0", "scan"])
    ap.add_argument("--centers", nargs="+")
    ap.add_argument("--methods", nargs="+", default=["A", "B"])
    ap.add_argument("--mutate", default="none", choices=["none", "noweights", "scramble", "noloo", "nohilo", "nofloor"])
    ap.add_argument("--mutates", nargs="+", default=["none", "noweights", "scramble"])
    ap.add_argument("--real", action="store_true")
    ap.add_argument("--dmax", type=float, default=3.3)
    ap.add_argument("--mp", action="store_true")
    ap.add_argument("--amps", nargs="+", type=int, default=[1])
    ap.add_argument("--ecc")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    if a.out and not os.path.realpath(a.out).startswith(os.path.realpath(RAW)):
        sys.exit("--out must be inside the raw-data clone " + RAW)
    {"plants": cmd_plants, "real": cmd_real, "dip": cmd_dip, "report": cmd_report, "detlimit": cmd_detlimit, "realreport": cmd_realreport, "diagreport": cmd_diagreport, "dipreport": cmd_dipreport, "p0check": cmd_p0check, "dip2": cmd_dip2, "dip2report": cmd_dip2report}[a.cmd](a)


if __name__ == "__main__":
    main()
