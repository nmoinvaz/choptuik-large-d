"""Independent review of Lemma B3.7's Gevrey certificate (issue #354; notes/P2_remaining.md 8).

Checks, per configuration (exit 1 if any fails):
    (C1) Phi'(t1, V) <= V in exact rationals at the certificate's t1 and V, read from its logs;
    (C2) own largest certified t1 (bisection; every point re-checked exactly), reported;
    (C3) term audit: each piece of the recursion (outer_rec.py), at its norm over k!, is at most the t^k coefficient
         of its Phi' term evaluated on the series of actual normalized norms, k <= K;
    (C4) agreement with b3_outer_m1.py, run as a program: values at x = 0.3, 0.75, 1.05, Taylor coefficients,
         G_k(0), G_k(1), relative difference <= 1e-30;
    (C5) ||D_k|| <= k! V_m t1^-k and ||S_k|| <= k! V_s t1^-k for k <= K, with the certificate's and own (t1, V).

    python3 review.py [--config=all|centre0.75|centre1.05|lc1.05] [--K=40] [--mutate=m0|drop_mu_m|sign]
                      [--json=out.json] [--no_t1]

Controls: --mutate=m0 (||D_0||/10 in Phi': C3 and C5 must fail), --mutate=drop_mu_m (the term (1+t) mu m / 2
dropped from Phi': C3 must fail), --mutate=sign (sign of [U Delta]_k flipped in the recursion: C4 must fail).
Run from solver/proof/review_354 or anywhere: paths are relative to this file.
"""

import json
import os
import re
import subprocess
import sys
import tempfile
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import outer_rec as orec  # noqa: E402
import phi_prime as pp  # noqa: E402

PROOF = os.path.dirname(HERE)
CONFIGS = {
    "centre0.75": ("centre", "0.75", "b3_gevrey_certificate_rho0.75.log"),
    "centre1.05": ("centre", "1.05", "b3_gevrey_certificate_rho1.05.log"),
    "lc1.05": ("lc", "1.05", "b3_gevrey_certificate_lc_rho1.05.log"),
}
LOG_LABELS = {"m (D)": "m", "s (S)": "s", "b~ (B_k+1)": "b", "mu~": "mu", "g (G)": "g", "kappa": "kap", "q": "q"}
XS = ("0.3", "0.75", "1.05")
AUDIT_TOL = mp.mpf(10) ** -60
AGREE_BAR = mp.mpf(10) ** -30


def read_cert_log(name):
    """t1 and V as printed by the certificate (exact decimals as printed)."""
    text = open(os.path.join(PROOF, name)).read()
    t1 = Fraction(re.search(r"certified t1 = ([0-9.eE+-]+)", text).group(1))
    V = {}
    for line in text.splitlines():
        mm = re.match(r"\s+(.+?)\s+V = ([0-9.eE+-]+)\s+Phi", line)
        if mm:
            V[LOG_LABELS[mm.group(1).strip()]] = Fraction(mm.group(2))
    assert set(V) == set(pp.VARS), V
    hdr = text.splitlines()[0]
    return t1, V, hdr


class TPS:
    """Truncated power series in t with mpmath coefficients (orders 0..N-1)."""

    def __init__(self, c):
        self.c = list(c)

    @staticmethod
    def const(a, N):
        return TPS([mp.mpf(a)] + [mp.mpf(0)] * (N - 1))

    def __add__(self, o):
        if isinstance(o, TPS):
            return TPS([a + b for a, b in zip(self.c, o.c)])
        c = list(self.c)
        c[0] += o
        return TPS(c)

    __radd__ = __add__

    def __mul__(self, o):
        if isinstance(o, TPS):
            N = len(self.c)
            out = [mp.mpf(0)] * N
            for i, a in enumerate(self.c):
                if a == 0:
                    continue
                for j in range(N - i):
                    out[i + j] += a * o.c[j]
            return TPS(out)
        return TPS([o * a for a in self.c])

    __rmul__ = __mul__


def fr2mp(x):
    return mp.mpf(x.numerator) / x.denominator


def norm_series(r, rho, K):
    """Actual normalized norms, the inputs of the audit."""
    f = [mp.factorial(k) for k in range(K + 1)]
    n = lambda p: orec.pnorm(p, rho)  # noqa: E731
    return {
        "m": [n(r["D"][k]) / f[k] for k in range(K + 1)],
        "s": [n(r["S"][k]) / f[k] for k in range(K + 1)],
        "b": [n(r["B"][k + 1]) / f[k] for k in range(K + 1)],
        "mu": [n(r["U"][k + 1]) / f[k] for k in range(K + 1)],
        "g": [n(r["G"][k]) / f[k] for k in range(K + 1)],
        "kap": [n(r["CB"][k]) / f[k] for k in range(K + 1)],
        "q": [n(r["Q"][k]) / f[k] for k in range(K + 1)],
    }


def audit(r, P, rho, K):
    """(C3). Returns (ok, worst ratio, where, per-term worst)."""
    N = K + 1
    ns = norm_series(r, rho, K)
    V = {v: TPS(ns[v]) for v in pp.VARS}
    t = TPS([mp.mpf(0), mp.mpf(1)] + [mp.mpf(0)] * (N - 2))
    Pm = pp.to_mp(P, 100)
    T = pp.terms(t, V, Pm)
    bound = {name: x for row in T.values() for name, x in row}
    worst, where = mp.mpf(0), None
    per = {}
    f = [mp.factorial(k) for k in range(K + 1)]
    for row in pp.VARS:
        for k in range(K + 1):
            for name, piece in r["pieces"][row].get(k, {}).items():
                a = orec.pnorm(piece, rho) / f[k]
                if a == 0:
                    continue
                bnd = bound[name].c[k] if name in bound else mp.mpf(0)
                ratio = a / bnd if bnd > 0 else mp.inf
                if name not in per or ratio > per[name][0]:
                    per[name] = (ratio, k)
                if ratio > worst:
                    worst, where = ratio, (name, k)
    # every term of Phi' must name a piece of the recursion
    names = {n for row in r["pieces"].values() for d in row.values() for n in d}
    unknown = sorted(set(bound) - names)
    if unknown:
        raise RuntimeError(f"terms of Phi' with no piece in the recursion: {unknown}")
    return worst <= 1 + AUDIT_TOL, worst, where, per


def bound_check(r, rho, t1, V, K):
    """(C5). max over k <= K of ||X_k|| t1^k / (k! V_x) for X = D, S."""
    t = fr2mp(t1)
    out = {}
    for key, seq, v in (("D", r["D"], "m"), ("S", r["S"], "s")):
        worst, at = mp.mpf(0), None
        for k in range(1 if key == "S" else 0, K + 1):
            ratio = orec.pnorm(seq[k], rho) * t**k / (mp.factorial(k) * fr2mp(V[v]))
            if ratio > worst:
                worst, at = ratio, k
        out[key] = (worst, at)
    return out


def agreement(r, gauge, K):
    """(C4). Runs b3_outer_m1.py as a program and compares its JSON with this recursion."""
    with tempfile.TemporaryDirectory() as td:
        out = os.path.join(td, "o.json")
        cmd = [sys.executable, os.path.join(PROOF, "b3_outer_m1.py"), str(K), f"--gauge={gauge}",
               "--xs=" + ",".join(XS), f"--out={out}"]
        subprocess.run(cmd, check=True, capture_output=True, cwd=PROOF)
        js = json.load(open(out))
    old = mp.mp.prec
    mp.mp.prec = 340
    try:
        val = lambda e: mp.mpc(mp.mpf(e[0]), mp.mpf(e[1]))  # noqa: E731
        worst, where, count = mp.mpf(0), None, 0
        vworst, vwhere, vcount = mp.mpf(0), None, 0

        def cmp(mine, theirs, label, poly=None, x=None):
            # relative difference; a value that vanishes by construction (a gauge condition such as G_k(1) = 0 in the
            # light-cone gauge, |value| <= 1e-50 of the size of its terms) is measured against the size of its terms
            nonlocal worst, where, count, vworst, vwhere, vcount
            d = abs(mine - theirs)
            s = max(abs(mine), abs(theirs))
            if poly is not None:
                size = sum((abs(c) * abs(x) ** j for j, c in enumerate(poly)), mp.mpf(0))
                if s <= mp.mpf(10) ** -50 * size:
                    vcount += 1
                    rel = mp.mpf(0) if d == 0 else (d / size if size > 0 else mp.inf)
                    if rel > vworst:
                        vworst, vwhere = rel, label
                    return
            count += 1
            rel = mp.mpf(0) if d == 0 else (d / s if s > 0 else mp.inf)
            if rel > worst:
                worst, where = rel, label

        assert len(js["series"]) == len(XS)
        for xkey, ser in js["series"].items():
            x = mp.mpf(xkey)
            for k in range(1, K + 1):
                cmp(orec.peval(r["D"][k], x), val(ser["D"][k - 1]), f"D_{k}({mp.nstr(x, 3)})", r["D"][k], x)
                cmp(orec.peval(r["S"][k], x), val(ser["S"][k - 1]), f"S_{k}({mp.nstr(x, 3)})", r["S"][k], x)
                cmp(orec.peval(r["G"][k], x), val(ser["G"][k - 1]), f"G_{k}({mp.nstr(x, 3)})", r["G"][k], x)
                cmp(orec.peval(r["B"][k + 1], x), val(ser["B"][k - 1]), f"B_{k + 1}({mp.nstr(x, 3)})", r["B"][k + 1], x)
        for j, lst in js["taylorD"].items():
            for k in range(1, K + 1):
                p = r["D"][k]
                c = p[int(j)] if int(j) < len(p) else mp.mpc(0)
                cmp(c, val(lst[k - 1]), f"D_{k}[x^{j}]")
        for j, lst in js["taylorG"].items():
            for k in range(1, K + 1):
                p = r["G"][k]
                c = p[int(j)] if int(j) < len(p) else mp.mpc(0)
                cmp(c, val(lst[k - 1]), f"G_{k}[x^{j}]")
        for k in range(1, K + 1):
            cmp(orec.peval(r["G"][k], 0), val(js["g0"][k - 1]), f"G_{k}(0)", r["G"][k], mp.mpf(0))
            cmp(orec.peval(r["G"][k], 1), val(js["g1"][k - 1]), f"G_{k}(1)", r["G"][k], mp.mpf(1))
        ok = worst <= AGREE_BAR and vworst <= AGREE_BAR
        return ok, worst, where, count, (vworst, vwhere, vcount)
    finally:
        mp.mp.prec = old


def fmt(x, n=7):
    return mp.nstr(mp.mpf(x) if not isinstance(x, Fraction) else fr2mp(x), n)


def run_config(name, K, mutate, do_t1, record):
    gauge, rho_s, logname = CONFIGS[name]
    rho = Fraction(rho_s)
    t1c, Vc, hdr = read_cert_log(logname)
    P = pp.params(gauge, rho, mutate=mutate if mutate in pp.MUTATIONS else "")
    print(f"== {name}: gauge {gauge}, rho {rho_s}, K {K}" + (f"  [MUTATED: {mutate}]" if mutate else ""))
    print(f"   certificate log {logname}: {hdr}")
    ok_all = True
    rec = {"gauge": gauge, "rho": rho_s, "t1_cert": str(t1c), "V_cert": {v: str(Vc[v]) for v in pp.VARS}}

    # (C1)
    ok, F = pp.certifies(t1c, Vc, P)
    print(f"(C1) Phi'(t1, V) <= V exactly at the certificate's t1 = {t1c}: {'PASS' if ok else 'FAIL'}")
    for v in pp.VARS:
        print(f"     {v:4s} V = {fmt(Vc[v])}  Phi' = {fmt(F[v], 10)}  ratio {fmt(F[v] / Vc[v], 8)}")
    rec["C1"] = {"ok": ok, "phi": {v: float(F[v]) for v in pp.VARS}}
    ok_all &= ok

    # own fixed point at the certificate's t1 (reported)
    Pm = pp.to_mp(P, 40)
    Vs = pp.fixed_point(fr2mp(t1c), Pm)
    if Vs is not None:
        print("     own minimal fixed point at that t1: " + ", ".join(f"{v} {mp.nstr(Vs[v], 7)}" for v in pp.VARS))
        rec["Vstar_at_cert_t1"] = {v: float(Vs[v]) for v in pp.VARS}
    else:
        print("     own system has no finite fixed point at that t1")

    # (C2)
    own = None
    if do_t1:
        lo, hi = pp.float_t0(P)
        tb, got = pp.largest_certified(P, lo)
        Vo, Fo, lam, _ = got
        ok2, _ = pp.certifies(tb, Vo, P)
        own = (tb, Vo)
        print(f"(C2) own t0 (float bisection) in [{lo:.7g}, {hi:.7g}]; largest certified t1 = {float(tb):.8g}"
              f" (re-checked exactly: {'yes' if ok2 else 'NO'}; spectral radius at V* {mp.nstr(lam, 6)})")
        print("     V = " + ", ".join(f"{v} {fmt(Vo[v])}" for v in pp.VARS))
        rec["C2"] = {"t0": [lo, hi], "t1": str(tb), "V": {v: str(Vo[v]) for v in pp.VARS}, "rechecked": ok2}
        ok_all &= ok2

    # the recursion
    r = orec.run_series(K, gauge=gauge, mutate="sign" if mutate == "sign" else "")
    old = mp.mp.prec
    mp.mp.prec = 340
    sc = orec.structure_check(r)
    print(f"     recursion: parity/degree violations, largest relative {mp.nstr(sc, 3)}")
    ok_all &= sc == 0

    # (C3)
    okA, worst, where, per = audit(r, P, rho, K)
    print(f"(C3) term audit k <= {K}: largest piece / term {mp.nstr(worst, 8)} at {where}: "
          f"{'PASS' if okA else 'FAIL'}")
    for nm in sorted(per):
        print(f"     {nm:8s} max {mp.nstr(per[nm][0], 6)} at k = {per[nm][1]}")
    rec["C3"] = {"ok": okA, "worst": str(worst), "where": where, "per": {k: [float(a), b] for k, (a, b) in per.items()}}
    ok_all &= okA

    # (C5)
    for label, tv in (("certificate", (t1c, Vc)), ("own", own)):
        if tv is None:
            continue
        bc = bound_check(r, rho, tv[0], tv[1], K)
        okB = all(bc[x][0] <= 1 for x in bc)
        print(f"(C5) ||D_k||, ||S_k|| / (k! V t1^-k), k <= {K}, {label} t1 = {float(tv[0]):.8g}: "
              f"D max {mp.nstr(bc['D'][0], 4)} (k = {bc['D'][1]}), S max {mp.nstr(bc['S'][0], 4)} "
              f"(k = {bc['S'][1]}): {'PASS' if okB else 'FAIL'}")
        rec[f"C5_{label}"] = {"ok": okB, "D": [float(bc["D"][0]), bc["D"][1]], "S": [float(bc["S"][0]), bc["S"][1]]}
        ok_all &= okB

    # (C4)
    okC, worst, where, count, (vw, vwh, vc) = agreement(r, gauge, K)
    print(f"(C4) agreement with b3_outer_m1.py over {count} numbers: largest relative difference "
          f"{mp.nstr(worst, 3)} at {where}; {vc} values zero by construction, largest difference over the size of "
          f"their terms {mp.nstr(vw, 3)} at {vwh}: {'PASS' if okC else 'FAIL'}")
    rec["C4"] = {"ok": okC, "worst": str(worst), "where": where, "count": count,
                 "vanishing": {"worst": str(vw), "where": vwh, "count": vc}}
    ok_all &= okC

    # norms for the record
    rec["norms"] = {
        "D": [mp.nstr(orec.pnorm(r["D"][k], rho), 20) for k in range(K + 1)],
        "S": [mp.nstr(orec.pnorm(r["S"][k], rho), 20) for k in range(K + 1)],
    }
    mp.mp.prec = old
    print(f"== {name}: {'ALL PASS' if ok_all else 'FAIL'}")
    record[name] = rec
    return ok_all


def main(argv):
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in argv if a.startswith("--"))
    names = list(CONFIGS) if opts.get("config", "all") == "all" else [opts["config"]]
    K = int(opts.get("K", 40))
    mutate = opts.get("mutate", "")
    if mutate and mutate not in pp.MUTATIONS + ("sign",):
        raise SystemExit(f"unknown mutation {mutate}")
    record = {"K": K, "mutate": mutate, "python": sys.version.split()[0], "mpmath": mp.__version__}
    ok = True
    for nm in names:
        ok &= run_config(nm, K, mutate, "no_t1" not in opts, record)
    if "json" in opts:
        with open(opts["json"], "w") as fh:
            json.dump(record, fh, indent=1, default=str)
    print("REVIEW PASS" if ok else "REVIEW FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
