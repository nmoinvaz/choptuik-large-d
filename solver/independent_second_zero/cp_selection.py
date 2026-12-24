"""Clark and Pimentel's finite-order selection estimator in the variables of S1, tested on the first and second zeros (#1326).

Their rule (arXiv:2612.11914, Sec. 3.2, Eqs. (3.17) and (3.33); arXiv:2612.11918, Eqs. (15) and (24)): the eigenvalue is a zero
of the amplitude C of the factorial growth of a series, C = lim_n chi^(n-kappa) a_n / Gamma(n-kappa).  At a finite order n the
condition a_n = 0 is imposed instead, a_n being a polynomial of degree n in the eigenvalue, and the roots that stay put as n
grows are kept.  In our variables the amplitude is S1(w, x) = sum_k sigma_k(w) x^k, x = A^2 (solver/inner_amp), and its
perturbative order k is the degree in x.  The same estimator is therefore the roots of the partial sum

    P_N(x; w) = sum_{k < N} sigma_k(w) x^k ,     N = number of coefficients (sigma_0 .. sigma_{N-1}).

At each node w the zero is the root of P_N nearest x0 (an argument; their rule has none, it orders the roots).  The crossing
w_c, where Im x1 changes sign, and x_c = Re x1(w_c) come from the quadratic through the three nodes' Im x1 and Re x1, as in
second_zero.py (v2).  No approximant, no Borel or Laplace step: sigma_k ~ 1/k!, so S1 is entire and P_N converges to it.

    python3 cp_selection.py zero --files F1,F2,F3 --nodes 1.09,1.10,1.11 --x0 13.5 --ncoef 8..23 --bracket 1.09,1.11
        --zero 2 --csv cp_selection_results.csv --label stored_second            (data; exit 0)
    python3 cp_selection.py fit --files F1,F2 --nodes 0.99,1.01 --out cp_first_fit.json      (first zero's planted family)
    python3 cp_selection.py planted --zero 1|2 --wp W --ncoef 17,20,23 --seeds 1,2,3,4,5 [--noise 1e-12]
        [--fit FIT.json] --csv cp_selection_planted.csv --label NAME [--mutate=wshift:DW|truncate:M]

Exit status.  zero: 0 unless an input is missing.  planted: 1 when, at the largest N of --ncoef, any seed has no crossing, a
crossing farther than 0.005 from w_p, or an x_c farther than 0.05 from x_p (the criteria written down before the runs,
C1 of the forecast file of the task; second_zero.py's P1 for w).  --mutate=wshift:DW moves the planted crossing to w_p + DW while the
criteria still test w_p, so a passing family must then exit 1.  --mutate=truncate:M uses M coefficients, which must fail.

Commands that write the CSVs of this directory (from solver/independent_second_zero, RAW = the raw-data clone):
    python3 cp_selection.py zero --files RAW/I82-win2/sigF_w1.09_K45_J1500_p1280.json,RAW/I82-win2/sigF_w1.10_K45_J1500_p1280.json,\
RAW/I82-win2/sigF_w1.11_K45_J1500_p1280.json --nodes 1.09,1.10,1.11 --x0 13.5 --bracket 1.09,1.11 --zero 2 --ncoef 8..23 \
        --csv cp_selection_results.csv --label stored_second
    python3 cp_selection.py zero --files RAW/T99-win2/scan45J1500/sigF_w0.9900_K45_J1500_p1280.json,\
RAW/T99-win2/scan45J1500/sigF_w1.0000_K45_J1500_p1280.json,RAW/T99-win2/scan45J1500/sigF_w1.0100_K45_J1500_p1280.json \
        --nodes 0.99,1.00,1.01 --x0 7.4 --bracket 0.99,1.01 --zero 1 --ncoef 8..23 \
        --csv cp_selection_results.csv --label stored_first
    python3 cp_selection.py planted --zero 2 --wp 1.095 --csv cp_selection_planted.csv --label kummer_second
    python3 cp_selection.py planted --zero 1 --wp 1.0 --fit cp_first_fit.json --csv cp_selection_planted.csv --label kummer_first
and the controls, each of which must exit 1 (a shift of 0.005 is the criterion's own width and does not fire; 0.02 does):
    python3 cp_selection.py planted --zero 1 --wp 1.0 --fit cp_first_fit.json --mutate=wshift:0.02 --csv cp_selection_planted.csv \
        --label kummer_first_mut_wshift
    python3 cp_selection.py planted --zero 1 --wp 1.0 --fit cp_first_fit.json --mutate=truncate:8 --csv cp_selection_planted.csv \
        --label kummer_first_mut_truncate
The long planted runs (exact coefficients, noise 0, N up to 71) that give the N this estimator needs:
    python3 cp_selection.py planted --zero 2 --wp 1.095 --ncoef 17,20,...,71 --seeds 1 --noise 0 --csv cp_selection_planted.csv \
        --label kummer_second_long                       (exit 0 when N = 71 passes; the same with --zero 1 --fit and
        kummer_first_long, and with --shift 1.3,0.65 and the labels ..._long_shift)
--shift 1.3,0.65 replaces S by e^{-zx} S, z near the middle of the Laplace-plane arc of the Kummer fits (za, zp of
cp_first_fit.json and kummer_fit.json), which removes the exponential growth of the coefficients and leaves the zeros alone.
Baseline, lapl.py's own estimator at the same coefficients (third_zero.py of branch wip/i1326-s1zeros, which this branch does
not have; the folder FIRST holds the T99-win2/scan45J1500 files renamed sigF_w0.99_K45_J1500_p1280.json and so on, so that its
glob finds them), written to cp_selection_baseline.csv:
    python3 third_zero.py zero --data RAW/I82-win2 --nodes 1.09,1.10,1.11 --x0 13.5+0j --bracket 1.09,1.11 \
        --ncoef 17,18,19,20,21,22,23 --csv cp_selection_baseline.csv --label lapl_second
    python3 third_zero.py zero --data FIRST --nodes 0.99,1.00,1.01 --x0 7.4+0j --bracket 0.98,1.02 \
        --ncoef 17,18,19,20,21,22,23 --csv cp_selection_baseline.csv --label lapl_first
Precision: mpmath, 60 digits; the 80-bit np.longdouble is not used.

Reference positions (not read by the estimator, only by the CSV's dw and dA columns):
    second zero  A 3.6685113, w/winf 1.0988427   hp/data/second_solution_limit.csv (finite-D solves read at D = infinity)
    first zero   A 2.71920576, w/winf 1 by the definition of winf   solver/inner_stokes/data/zeros_by_M.csv (M = 9 limit)
"""
import argparse
import csv
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

DPS = 60
REF = {
    "1": {"w": mp.mpf("1"), "A": mp.mpf("2.71920576"), "x": mp.mpf("7.4")},
    "2": {"w": mp.mpf("1.0988427"), "A": mp.mpf("3.6685113"), "x": mp.mpf("13.5")},
}
X_PLANT = {"1": mp.mpf("7.4"), "2": mp.mpf("13.5")}
COLS = ["label", "zero", "kind", "shift", "seed", "ncoef", "w1", "w2", "w3", "re_x1", "re_x2", "re_x3", "im_x1", "im_x2", "im_x3",
        "step", "w_cross", "x_cross", "A_cross", "dw", "dA", "dx"]


def load_sigma(path):
    d = json.load(open(path))
    return [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in d["sigma_str"]]


def shifted(sig, z):
    """Coefficients of e^{-z x} S(x): d_n = sum_j sigma_j (-z)^(n-j)/(n-j)!  (d_n uses sigma_0..sigma_n only, so truncating
    d at N is the N-coefficient estimator).  The factor has no zero, so the zero set of S is unchanged."""
    if z is None:
        return sig
    return [mp.fsum(sig[j] * (-z) ** (n - j) / mp.factorial(n - j) for j in range(n + 1)) for n in range(len(sig))]


def parse_shift(s):
    if not s:
        return None
    re_, im_ = s.split(",")
    return mp.mpc(mp.mpf(re_), mp.mpf(im_))


def root_near(sig, N, x0):
    """The root of P_N nearest x0 (all N-1 roots, 60 digits)."""
    c = [sig[k] for k in range(N)]
    rts = mp.polyroots(c[::-1], maxsteps=4000, extraprec=600)
    return min(rts, key=lambda r: abs(r - x0))


def lagrange(ws, ys, w):
    out = mp.mpf(0)
    for i, wi in enumerate(ws):
        t = ys[i]
        for j, wj in enumerate(ws):
            if j != i:
                t = t * (w - wj) / (wi - wj)
        out += t
    return out


def quad_crossing(ws, ys, lo, hi):
    """The root in [lo, hi] of the quadratic through (ws, ys); None when there is none, the one nearest the middle when two."""
    f = lambda w: lagrange(ws, ys, w)
    # coefficients of the interpolating quadratic from three exact evaluations
    f0, f1, f2 = f(mp.mpf(0)), f(mp.mpf(1)), f(mp.mpf(-1))
    a, b, c = (f1 + f2) / 2 - f0, (f1 - f2) / 2, f0
    if a == 0:
        rts = [-c / b] if b != 0 else []
    else:
        disc = b * b - 4 * a * c
        if disc < 0:
            return None
        s = mp.sqrt(disc)
        rts = [(-b + s) / (2 * a), (-b - s) / (2 * a)]
    rts = [r for r in rts if lo <= r <= hi]
    if not rts:
        return None
    mid = (lo + hi) / 2
    return min(rts, key=lambda r: abs(r - mid))


def estimate(sigs, ws, x0, N, bracket, z=None):
    """sigs: the three nodes' coefficient lists.  Returns the row fields."""
    sigs = [shifted(sg, z) for sg in sigs]
    xs, step = [], mp.mpf(0)
    for sg in sigs:
        x = root_near(sg, N, x0)
        xp = root_near(sg, N - 1, x0)
        step = max(step, abs(x - xp))
        xs.append(x)
    wc = quad_crossing(ws, [x.imag for x in xs], mp.mpf(bracket[0]), mp.mpf(bracket[1]))
    xc = None
    if wc is not None:
        xc = lagrange(ws, [x.real for x in xs], wc)
    return xs, step, wc, xc


def row(label, zero, kind, seed, N, ws, xs, step, wc, xc, z=None):
    ref = REF[zero]
    r = {"label": label, "zero": zero, "kind": kind, "shift": "none" if z is None else mp.nstr(z, 6), "seed": seed,
         "ncoef": N, "step": mp.nstr(step, 4)}
    for i in range(3):
        r[f"w{i + 1}"] = mp.nstr(ws[i], 6)
        r[f"re_x{i + 1}"] = mp.nstr(xs[i].real, 12)
        r[f"im_x{i + 1}"] = mp.nstr(xs[i].imag, 6)
    if wc is None:
        for k in ("w_cross", "x_cross", "A_cross", "dw", "dA", "dx"):
            r[k] = ""
    else:
        r["w_cross"] = mp.nstr(wc, 10)
        r["x_cross"] = mp.nstr(xc, 10)
        A = mp.sqrt(xc)
        r["A_cross"] = mp.nstr(A, 10)
        r["dw"] = mp.nstr(wc - ref["w"], 4)
        r["dA"] = mp.nstr(A - ref["A"], 4)
        r["dx"] = ""
    return r


def write_rows(path, rows):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, COLS)
        if new:
            w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in COLS})


def parse_ncoef(s):
    out = []
    for part in s.split(","):
        if ".." in part:
            a, b = part.split("..")
            out += list(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return out


def cmd_zero(a):
    mp.mp.dps = DPS
    ws = [mp.mpf(w) for w in a.nodes.split(",")]
    sigs = [load_sigma(p) for p in a.files.split(",")]
    nmax = min(len(s) for s in sigs)
    ns = [n for n in parse_ncoef(a.ncoef) if n <= nmax]
    bracket = a.bracket.split(",")
    x0 = mp.mpf(a.x0)
    z = parse_shift(a.shift)
    rows = []
    for N in ns:
        xs, step, wc, xc = estimate(sigs, ws, x0, N, bracket, z)
        rows.append(row(a.label, a.zero, "data", "", N, ws, xs, step, wc, xc, z))
        r = rows[-1]
        print(f"N {N:3d}  w_c {r['w_cross'] or 'none':>14}  A_c {r['A_cross'] or '-':>12}  dw {r['dw'] or '-':>10}  "
              f"dA {r['dA'] or '-':>10}  step {r['step']}", flush=True)
    if a.csv:
        write_rows(a.csv, rows)
    return 0


# ---- the planted family: planted.py's Kummer family with nodes and a plant point as arguments ----

def kummer_sigma(za, dz, aa, b, eps, K):
    k1 = [mp.rf(aa, m) * dz ** m / (mp.rf(b, m) * mp.factorial(m)) for m in range(K + 1)]
    k2 = [mp.rf(aa + 1, m) * dz ** m / (mp.rf(b + mp.mpf(3) / 2, m) * mp.factorial(m)) for m in range(K + 1)]
    e = [za ** j / mp.factorial(j) for j in range(K + 1)]
    return [mp.fsum(e[n - m] * (k1[m] + eps * k2[m]) for m in range(n + 1)) / (1 + eps) for n in range(K + 1)]


class Kummer:
    """S(x; w) = e^{za x} [1F1(a + da; b; dz x) + eps 1F1(a + da + 1; b + 3/2; dz x)] / (1 + eps), (za, zp, a, b) linear in w
    between two fitted nodes, da solved so that S(x_p; w_p) = 0 (planted.py, issue #203)."""

    def __init__(self, fit, wlo, whi, wp, xp, eps=mp.mpf("0.05"), shift=mp.mpf(0)):
        self.fit, self.wlo, self.whi, self.eps = fit, mp.mpf(wlo), mp.mpf(whi), eps
        self.wp, self.xp = mp.mpf(wp) + shift, mp.mpf(xp)
        self.da = mp.mpc(0)
        self.da = mp.findroot(lambda d: self._S(self.xp, self.wp, d), (mp.mpc(0), mp.mpc("0.01", "0.01")), solver="secant",
                              tol=mp.mpf("1e-40"), maxsteps=300)

    def params(self, w):
        out = []
        for key in ("za", "zp", "a", "b"):
            lo = mp.mpc(*self.fit[self.klo][key])
            hi = mp.mpc(*self.fit[self.khi][key])
            out.append(lo + (hi - lo) * (mp.mpf(w) - self.wlo) / (self.whi - self.wlo))
        return out

    klo, khi = "lo", "hi"

    def _S(self, x, w, da):
        za, zp, aa, b = self.params(w)
        dz = zp - za
        return mp.exp(za * x) * (mp.hyp1f1(aa + da, b, dz * x) + self.eps * mp.hyp1f1(aa + da + 1, b + mp.mpf(3) / 2, dz * x)) \
            / (1 + self.eps)

    def sigma(self, w, K):
        za, zp, aa, b = self.params(w)
        return kummer_sigma(za, zp - za, aa + self.da, b, self.eps, K)


def noisy(sig, seed, rel):
    import numpy as np
    g = np.random.RandomState(seed).standard_normal((len(sig), 2))
    return [s * (1 + mp.mpf(rel) * mp.mpc(float(g[n, 0]), float(g[n, 1]))) for n, s in enumerate(sig)]


def load_family(zero, fitpath):
    """(fit dict with keys lo/hi, wlo, whi, plant x) for the zero."""
    if zero == "2":
        fit = json.load(open(os.path.join(HERE, "kummer_fit.json")))
        return {"lo": fit["1.09"], "hi": fit["1.11"]}, "1.09", "1.11"
    fit = json.load(open(fitpath))
    return {"lo": fit["lo"], "hi": fit["hi"]}, fit["wlo"], fit["whi"]


def cmd_planted(a):
    mp.mp.dps = DPS
    zero = a.zero
    fit, wlo, whi = load_family(zero, a.fit)
    shift = mp.mpf(0)
    ncoef = parse_ncoef(a.ncoef)
    if a.mutate and a.mutate.startswith("wshift:"):
        shift = mp.mpf(a.mutate.split(":")[1])
    if a.mutate and a.mutate.startswith("truncate:"):
        ncoef = [int(a.mutate.split(":")[1])]
    z = parse_shift(a.shift)
    fam = Kummer(fit, wlo, whi, a.wp, X_PLANT[zero], shift=shift)
    wp = mp.mpf(a.wp)
    step = mp.mpf("0.01")
    ws = [wp - step, wp, wp + step]
    bracket = (wp - 2 * step, wp + 2 * step)
    K = max(ncoef) + 2
    exact = [fam.sigma(w, K) for w in ws]
    xp = X_PLANT[zero]
    fails = 0
    rows = []
    for N in ncoef:
        for seed in parse_ncoef(a.seeds):
            sigs = [noisy(s, seed * 10 + i, mp.mpf(a.noise)) for i, s in enumerate(exact)]
            xs, st, wc, xc = estimate(sigs, ws, xp, N, bracket, z)
            r = row(a.label, zero, "planted", seed, N, ws, xs, st, wc, xc, z)
            # the planted truth is wp (criteria) and xp, not the data's reference
            if wc is not None:
                r["dw"] = mp.nstr(wc - wp, 4)
                r["dA"] = mp.nstr(mp.sqrt(xc) - mp.sqrt(xp), 4)
                r["dx"] = mp.nstr(xc - xp, 4)
            rows.append(r)
            ok = wc is not None and abs(wc - wp) <= mp.mpf("0.005") and abs(xc - xp) <= mp.mpf("0.05")
            if N == max(ncoef) and not ok:
                fails += 1
            print(f"N {N:3d} seed {seed:2d}  w_c {r['w_cross'] or 'none':>14}  dw {r['dw'] or '-':>10}  dx {r['dx'] or '-':>10}  "
                  f"{'ok' if ok else 'FAIL'}", flush=True)
    if a.csv:
        write_rows(a.csv, rows)
    print(f"seeds failing at N = {max(ncoef)}: {fails}")
    return 1 if fails else 0


def cmd_fit(a):
    """Kummer parameters at two nodes of the first zero, by fit_kummer.py's least squares (Levenberg-Marquardt) on sigma_1..22."""
    mp.mp.dps = 30
    import fit_kummer
    ws = a.nodes.split(",")
    files = a.files.split(",")
    out = {"wlo": ws[0], "whi": ws[1]}
    for key, f in zip(("lo", "hi"), files):
        res = fit_kummer.fit_node(f)
        out[key] = res
        print(key, {k: v for k, v in res.items() if k != "abs_log_ratio"}, "max |log ratio|",
              f"{max(res['abs_log_ratio']):.2e}", flush=True)
    json.dump(out, open(a.out, "w"), indent=1)
    return 0


def main(argv):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    z = sub.add_parser("zero")
    z.add_argument("--files", required=True)
    z.add_argument("--nodes", required=True)
    z.add_argument("--x0", required=True)
    z.add_argument("--bracket", required=True)
    z.add_argument("--zero", choices=["1", "2"], required=True)
    z.add_argument("--ncoef", default="8..23")
    z.add_argument("--csv")
    z.add_argument("--shift", help="RE,IM of z: use the coefficients of e^{-zx} S(x) (same zeros)")
    z.add_argument("--label", default="data")
    f = sub.add_parser("fit")
    f.add_argument("--files", required=True)
    f.add_argument("--nodes", required=True)
    f.add_argument("--out", required=True)
    q = sub.add_parser("planted")
    q.add_argument("--zero", choices=["1", "2"], required=True)
    q.add_argument("--wp", required=True)
    q.add_argument("--ncoef", default="17,20,23")
    q.add_argument("--seeds", default="1,2,3,4,5")
    q.add_argument("--noise", default="1e-12")
    q.add_argument("--fit")
    q.add_argument("--csv")
    q.add_argument("--shift", help="RE,IM of z: use the coefficients of e^{-zx} S(x) (same zeros)")
    q.add_argument("--label", default="planted")
    q.add_argument("--mutate")
    a = p.parse_args(argv)
    return {"zero": cmd_zero, "fit": cmd_fit, "planted": cmd_planted}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
