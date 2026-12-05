#!/usr/bin/env python3
"""#1207: gamma(D) as one Chebyshev series in the cut formula's variable zeta (hp/formula_cut_fit.py's form for Delta), with
gamma(inf) = 1/2 imposed, and its predictions of gamma at D 3, 3.05, 3.1, 3.2 and 3.3 before #1203 computes them.

    gamma(D) = sum_{k=0}^{K} c_k T_k(2 zeta - 1),  zeta = u - sqrt(u^2 - 1),  u = (2 n - (1 + n_s)) / (1 - n_s),  n = D - 2;

zeta = 0 at D = infinity (gamma = 1/2 there, imposed exactly by eliminating c_0) and 1 at D = 3, where the series has a square
root branch point in D. The weighted least squares run at 256 bits (python-flint), as formula_cut_fit.py.

Data: hp/data/gamma_all.csv as at --data-commit (default 0ba3e99b, before #1203's runs), per D the row of the largest M.
sigma: the row's err where it has one (8 of the 93 D); the others have none, and get an assumed sigma, which is a choice and so a
fit choice below: A = 1e-7 for D <= 36 and 6e-5 above (README: the computed gamma scatter by up to 6e-5 above D 36), B = ten
times A.

Fit choices: n_s in {-9, -11, -16} (the cut's left end D_s = n_s + 2, not known: #1205) x sigma in {A, B} x K in
{K* - 1, K*, K* + 1}, K* the K in 4..16 with the smallest leave-one-out rms of r / sigma for that (n_s, sigma). Value: the
median over the 18 fits; the quoted +- is half their range (a spread over fit choices, not an error bar).

Pass rules (written before the real fit was run):
  P1 planted, in the model's class: the central fit's own series, sampled at the data's D with gaussian noise at sigma, run
     through the same choices; at every target D the recovered value lies within the plant run's own spread (floored at
     1e-9) of the plant's truth.
  P2 planted, outside it: README's rational gamma formula (solver/data/formula_coefficients.json, a function analytic at
     D = 3 with poles at D -13.3 and -20.4), sampled and run the same way; the same rule.
  P3 control: the real data with the D 3.7 point moved by 20 sigma; the central fit's max |r| / sigma must exceed 3.5.
Exit 1 if P1, P2 or P3 fails.
    cd hp && python3 gamma_cut_fit.py [--data-commit SHA] [--json OUT]
"""
import ast
import csv
import io
import json
import os
import random
import subprocess
import sys

from flint import arb, arb_mat, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
ctx.prec = 256
COMMIT = sys.argv[sys.argv.index("--data-commit") + 1] if "--data-commit" in sys.argv else "0ba3e99b"
TARGETS = [3.0, 3.05, 3.1, 3.2, 3.3]
NSS = [-9.0, -11.0, -16.0]
KS = range(4, 17)


def data():
    """{D: (gamma, sigma_or_None)} from gamma_all.csv at COMMIT, the largest M per D"""
    text = subprocess.run(["git", "-C", HERE, "show", f"{COMMIT}:hp/data/gamma_all.csv"], capture_output=True, text=True,
                          check=True).stdout
    best = {}
    for r in csv.DictReader(io.StringIO(text)):
        D = round(float(r["D"]), 6)
        if D not in best or int(r["M"]) > int(best[D]["M"]):
            best[D] = r
    return {D: (r["gamma"], float(r["err"]) if r["err"] else None) for D, r in sorted(best.items())}


def sigma(D, err, mode):
    if err is not None:
        return err
    s = 1e-7 if D <= 36 else 6e-5
    return s * (10 if mode == "B" else 1)


def zeta(d, ns):
    n = arb(d) - 2
    u = (2 * n - (1 + arb(ns))) / (1 - arb(ns))
    return u - (u * u - 1).sqrt()


def cheb(x, k):
    T = [arb(1), x]
    for _ in range(k - 1):
        T.append(2 * x * T[-1] - T[-2])
    return T[:k + 1]


def fit(pts, ns, K):
    """pts: [(D, y (str or arb), sigma)]; gamma(inf) = sum (-1)^k c_k = 1/2 exactly, by eliminating c_0 (T_k(-1) = (-1)^k).
    Returns the coefficients c_0..c_K (arb mids)"""
    rows, rhs = [], []
    for d, y, s in pts:
        T = cheb(2 * zeta(d, ns) - 1, K)
        rows.append([(T[k] - (1 if k % 2 == 0 else -1)) / arb(s) for k in range(1, K + 1)])
        rhs.append((arb(y) - arb("0.5")) / arb(s))
    W = arb_mat(rows)
    Wt = W.transpose()
    N, g = Wt * W, Wt * arb_mat([[v] for v in rhs])
    Nm = arb_mat([[arb(N[i, j].mid()) for j in range(N.ncols())] for i in range(N.nrows())])
    gm = arb_mat([[arb(g[i, 0].mid())] for i in range(g.nrows())])
    c = Nm.solve(gm)
    c = [arb(c[i, 0].mid()) for i in range(c.nrows())]
    c0 = arb("0.5") - sum(((1 if k % 2 == 0 else -1) * c[k - 1] for k in range(1, K + 1)), arb(0))
    return [c0] + c


def ev(c, d, ns):
    return sum((ci * t for ci, t in zip(c, cheb(2 * zeta(d, ns) - 1, len(c) - 1))), arb(0))


def resid(c, pts, ns):
    return [float((ev(c, d, ns) - arb(y)) / arb(s)) for d, y, s in pts]


def loo_rms(pts, ns, K):
    tot = 0.0
    for i in range(len(pts)):
        c = fit(pts[:i] + pts[i + 1:], ns, K)
        d, y, s = pts[i]
        tot += float((ev(c, d, ns) - arb(y)) / arb(s)) ** 2
    return (tot / len(pts)) ** 0.5


def run(raw):
    """raw: {D: (y, err)}; every fit choice; returns (choices [(ns, mode, K, coeffs, maxr)], predictions per target)"""
    choices = []
    for ns in NSS:
        for mode in ("A", "B"):
            pts = [(d, y, sigma(d, e, mode)) for d, (y, e) in raw.items()]
            ks = [k for k in KS if k < len(pts) - 2]
            kstar = min(ks, key=lambda k: loo_rms(pts, ns, k))
            for K in (kstar - 1, kstar, kstar + 1):
                c = fit(pts, ns, K)
                choices.append((ns, mode, K, c, max(abs(r) for r in resid(c, pts, ns))))
    pred = {}
    for t in TARGETS:
        vals = sorted(float(ev(c, t, ns)) for ns, _m, _k, c, _r in choices)
        pred[t] = (vals[(len(vals) - 1) // 2], (vals[-1] - vals[0]) / 2)
    return choices, pred


def rational_gamma(D):
    J = json.load(open(os.path.join(HERE, "..", "solver", "data", "formula_coefficients.json")))
    e_, f_ = ([arb(v) for v in (ast.literal_eval(J[k]) if isinstance(J[k], str) else J[k])] for k in ("e", "f"))
    x = 1 / (arb(D) - 2)
    num = sum((ek * x ** k for k, ek in enumerate(e_)), arb(0))
    den = 1 + sum((fk * x ** (k + 1) for k, fk in enumerate(f_)), arb(0))
    return num / den


def plant(raw, truth, rng):
    out = {}
    for d, (y, e) in raw.items():
        s = sigma(d, e, "A")
        out[d] = (arb(truth(d)) + arb(rng.gauss(0, 1) * s), e)
    return out


def main():
    raw = data()
    print(f"gamma_all.csv at {COMMIT}: {len(raw)} D from {min(raw)} to {max(raw)}; "
          f"{sum(e is not None for _y, e in raw.values())} with an err")
    choices, pred = run(raw)
    cen = sorted(choices, key=lambda ch: float(ev(ch[3], 3.05, ch[0])))[(len(choices) - 1) // 2]
    print("fits (n_s, sigma, K, max|r|/sigma):", [(ns, m, k, round(r, 2)) for ns, m, k, _c, r in choices])
    for t, (v, h) in pred.items():
        print(f"  gamma({t}) = {v:.9f} +- {h:.2e} (half range over {len(choices)} fits)")
    rng = random.Random(1207)
    ok = True
    ns0, _m0, _k0, c0, _r0 = cen
    for name, truth in (("P1 plant in class", lambda d: ev(c0, d, ns0)), ("P2 rational formula", rational_gamma)):
        _ch, pp = run(plant(raw, truth, rng))
        worst = []
        for t in TARGETS:
            err = abs(pp[t][0] - float(truth(t)))
            worst.append((t, err, max(pp[t][1], 1e-9)))
        passed = all(e <= h for _t, e, h in worst)
        ok &= passed
        print(f"{name}: {'PASS' if passed else 'FAIL'}; |recovered - truth| vs spread:",
              [(t, f"{e:.1e}", f"{h:.1e}") for t, e, h in worst])
    bad = dict(raw)
    y, e = bad[3.7]
    bad[3.7] = (arb(y) + 20 * arb(sigma(3.7, e, "A")), e)
    pts = [(d, yy, sigma(d, ee, "A")) for d, (yy, ee) in bad.items()]
    mr = max(abs(r) for r in resid(fit(pts, ns0, cen[2]), pts, ns0))
    fired = mr > 3.5
    ok &= fired
    print(f"P3 control (D 3.7 moved by 20 sigma): max|r|/sigma {mr:.1f}: {'fires' if fired else 'DOES NOT FIRE'}")
    print("checks:", "PASS" if ok else "FAIL")
    if "--json" in sys.argv:
        json.dump({"data_commit": COMMIT, "predictions": {str(t): v for t, v in pred.items()},
                   "fits": [(ns, m, k, r) for ns, m, k, _c, r in choices], "ok": ok},
                  open(sys.argv[sys.argv.index("--json") + 1], "w"), indent=1)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
