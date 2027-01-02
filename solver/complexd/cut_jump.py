"""
Step 1 of #1232: the jump rho(x) = Im Delta_f(x + i0) of the cut formula (A7, K 48 and K 56) on the cut [D_s, 3].

    Delta_f(D) = sum_k c_k T_k(2 zeta - 1),  zeta = u - sqrt(u - 1) sqrt(u + 1),  u = (2 D - 3 - D_s) / (3 - D_s)

On the cut u is in (-1, 1), and at x + i0 the principal roots give zeta = u - i sqrt(1 - u^2), |zeta| = 1. The closed form
here (forward recurrence of T_k, nothing shared with the evaluator but the coefficients) is checked against #1227's
evaluator (cutcont.py, mpmath, Clenshaw, principal roots at D = x + i eps), against python-flint's real formula, and
against the stored complex-D solves. Criteria: raw I1232-dh370/criteria.md, section Step 1; checks S1a-S1e.

--mutate breaks one input on purpose: conj (zeta conjugated in the closed form), halfplane (the wrong root below the
real axis), other (the other root of the evaluator), off (rho read at x + 0.01i instead of x + i0). The selftest runs all
four and exits non-zero unless each one fails the check it is aimed at and the unmutated run passes.

usage: python3 cut_jump.py INPUTS OUTDIR [--mutate NAME | --selftest]
INPUTS holds formula_cut_refit_ns-18.2_K{48,56}_allrows.json, cutcont.py (raw I1227-sprite) and the stored states
march_N32_plain_adaptive_D10_+1.npz, march_N48_plain_adaptive_D10_+1.npz, march_N32_plain_adaptive_re5_D5_+1.npz (raw
I1225-dh370/march).

Copies of all of them are in folder I1232-dh370 of choptuik-large-d-raw (commit 43695c8a3), under inputs. The clone, from
the repository root, is
    git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw
and the selftest on them, from solver/complexd:
    python3 cut_jump.py ../../../choptuik-large-d-raw/I1232-dh370/inputs /tmp/cut_jump --selftest
"""
import argparse, importlib.util, json, os, sys
import numpy as np
import mpmath as mp

DPS = 60   # set in main(), so that an import leaves the caller's precision alone
XS = ["2.9", "2.5", "2", "1", "0", "-5", "-10", "-15"]
I = mp.mpc(0, 1)
CONTROLS = {"conj": "S1a", "halfplane": "S1b", "other": "S1c", "off": "S1d"}
STATES = [("march_N32_plain_adaptive_D10_+1.npz", 32), ("march_N48_plain_adaptive_D10_+1.npz", 48),
          ("march_N32_plain_adaptive_re5_D5_+1.npz", 32)]


def load_cutcont(path):
    spec = importlib.util.spec_from_file_location("cutcont", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def load_inputs(d):
    cc = load_cutcont(os.path.join(d, "cutcont.py"))
    Js = {K: json.load(open(os.path.join(d, f"formula_cut_refit_ns-18.2_K{K}_allrows.json"))) for K in (48, 56)}
    return cc, Js


def cheb_sum(cs, X):
    """sum c_k T_k(X) by the forward recurrence"""
    t0, t1 = mp.mpf(1), X
    s = mp.mpf(cs[0]) + mp.mpf(cs[1]) * X
    for ck in cs[2:]:
        t0, t1 = t1, 2 * X * t1 - t0
        s += mp.mpf(ck) * t1
    return s


def terms(cs, X):
    """the terms c_k T_k(X) of the series"""
    t0, t1 = mp.mpf(1), X
    out = [mp.mpf(cs[0]), mp.mpf(cs[1]) * X]
    for ck in cs[2:]:
        t0, t1 = t1, 2 * X * t1 - t0
        out.append(mp.mpf(ck) * t1)
    return out


def tail_size(J, z):
    """(|sum|, |last term|, largest |term|) of the series at zeta = z"""
    t = terms(J["c"], 2 * z - 1)
    return abs(sum(t)), abs(t[-1]), max(abs(v) for v in t)


def closed(J, x, mut=None):
    """Delta_f(x + i0) for x on the cut; returns (u, zeta, Delta)"""
    Ds = mp.mpf(J["n_s_exact"]) + 2
    u = (2 * mp.mpf(x) - 3 - Ds) / (3 - Ds)
    if abs(u) > 1 + mp.mpf("1e-40"):
        raise ValueError(f"x = {x} is off the cut")
    s = mp.sqrt(1 - u * u) if abs(u) < 1 else mp.mpf(0)
    z = u + I * s if mut == "conj" else u - I * s
    return u, z, cheb_sum(J["c"], 2 * z - 1)


def check_S1a(cc, Js, mut):
    rows, worst, zerr = [], mp.mpf(0), mp.mpf(0)
    for K, J in Js.items():
        f = cc.Formula(J)
        for x in XS:
            u, z, dc = closed(J, x, mut)
            de = f.value(cc.cplx(x, "1e-30"))
            e = abs(dc - de) / abs(dc)
            worst, zerr = max(worst, e), max(zerr, abs(abs(z) - 1))
            rows.append(dict(K=K, x=x, rel_err=float(e), abs_Delta=float(abs(dc))))
    return dict(name="S1a", ok=bool(worst < mp.mpf("1e-20") and zerr < mp.mpf("1e-50")), worst=float(worst),
                worst_absz_minus_1=float(zerr), rule="|closed - evaluator(x + 1e-30 i)| / |closed| < 1e-20 and ||zeta| - 1| < 1e-50", rows=rows)


def check_S1b(cc, Js, mut):
    worst, rows = mp.mpf(0), []
    below = "halfplane" if mut == "halfplane" else "principal"
    for K, J in Js.items():
        f = cc.Formula(J)
        for x in XS:
            for eps in ("1e-30", "0.5"):
                a = f.value(cc.cplx(x, "-" + eps), below)
                b = mp.conj(f.value(cc.cplx(x, eps)))
                e = abs(a - b)
                worst = max(worst, e)
                rows.append(dict(K=K, x=x, eps=eps, err=float(e)))
    return dict(name="S1b", ok=bool(worst < mp.mpf("1e-30")), worst=float(worst),
                rule="|Delta(x - i eps) - conj Delta(x + i eps)| < 1e-30, eps = 1e-30 and 0.5", rows=rows)


def check_S1c(cc, Js, mut):
    worst, rows = mp.mpf(0), []
    br = "other" if mut == "other" else "principal"
    for K, J in Js.items():
        f = cc.Formula(J)
        for D in ("4", "10", "1000"):
            a = f.value(cc.cplx(D, "0"), br)
            b = mp.mpf(cc.real_flint(J, D).str(70, radius=False))
            e = abs(a - b) / abs(b)
            worst = max(worst, e)
            rows.append(dict(K=K, D=D, rel_err=float(e)))
    return dict(name="S1c", ok=bool(worst < mp.mpf("1e-30")), worst=float(worst),
                rule="|evaluator(D) - python-flint real formula| / |.| < 1e-30 at D = 4, 10, 1000", rows=rows)


def rho(J, x, mut, cc):
    """Im Delta_f(x + i0) of the closed form; with the mutation off, Im Delta_f(x + 0.01 i) of the evaluator"""
    if mut == "off":
        return mp.im(cc.Formula(J).value(cc.cplx(x, "0.01")))
    return mp.im(closed(J, x)[2])


def check_S1d(cc, Js, mut):
    out, ok = [], True
    for K, J in Js.items():
        cs = [mp.mpf(c) for c in J["c"]]
        Ds = mp.mpf(J["n_s_exact"]) + 2
        r3 = rho(J, "3", mut, cc)
        re3 = mp.re(closed(J, "3")[2])
        rf = mp.mpf(cc.real_flint(J, "3").str(70, radius=False))
        d3 = mp.mpf(J["Delta_3"])
        C = -4 * sum(c * k * k for k, c in enumerate(cs)) / mp.sqrt(3 - Ds)       # rho / sqrt(3 - x) at the endpoint
        row = dict(K=K, rho3=float(r3), re3_minus_flint=float(abs(re3 - rf)), re3_minus_file_rel=float(abs(re3 - d3) / abs(d3)),
                   Delta_3_file=J["Delta_3"], C_sqrt_law=float(C), ratios={})
        ok &= bool(abs(r3) < mp.mpf("1e-40") and abs(re3 - rf) < mp.mpf("1e-30") and abs(re3 - d3) / abs(d3) < mp.mpf("1e-13"))
        for dl in ("1e-4", "1e-6", "1e-8"):
            q = rho(J, mp.nstr(3 - mp.mpf(dl), 40), mut, cc) / mp.sqrt(mp.mpf(dl))
            row["ratios"][dl] = dict(ratio=float(q), rel_dev_from_C=float(abs(q / C - 1)))
        ok &= bool(row["ratios"]["1e-8"]["rel_dev_from_C"] < 1e-3 and row["ratios"]["1e-6"]["rel_dev_from_C"] < 1e-2)
        out.append(row)
    return dict(name="S1d", ok=bool(ok), rows=out,
                rule="rho(3) < 1e-40; Re closed(3) = python-flint(3) to 1e-30 and = the file's Delta_3 (15 digits) to 1e-13 relative; "
                     "rho(3 - d)/sqrt(d) within 1e-3 of C = -4 sum c_k k^2 / sqrt(3 - D_s) at d = 1e-8 and 1e-2 at d = 1e-6 (all three reported)")


def check_S1e(cc, Js, inputs, mut):
    rows, ok = [], True
    for fn, N in STATES:
        d = np.load(os.path.join(inputs, fn))
        D = cc.cplx(repr(float(d["D_re"])), repr(float(d["D_im"])))
        dz = complex(d["z"][-1])
        for K, J in Js.items():
            f = cc.Formula(J)
            dp, do = f.value(D), f.value(D, "other")
            e, eo = float(abs(mp.mpc(dz) - dp)), float(abs(mp.mpc(dz) - do))
            rows.append(dict(state=fn, N=N, K=K, D=str(D), diff_principal=e, diff_other=eo))
            if K == 48:
                ok &= e <= 1e-3 and eo > 1e-2
    return dict(name="S1e", ok=bool(ok), rows=rows,
                rule="K 48: |Delta_solve - Delta_f| <= 1e-3 at the three stored solves, and the other root's difference > 1e-2 (else the check cannot tell the roots apart)")


def run_checks(cc, Js, inputs, mut):
    return [check_S1a(cc, Js, mut), check_S1b(cc, Js, mut), check_S1c(cc, Js, mut), check_S1d(cc, Js, mut),
            check_S1e(cc, Js, inputs, mut)]


def table(cc, Js):
    """one row per x; last_cut and last_im1 are |last term| / |sum| of the series on the cut and at x + 1i (a series whose
    last term is not small against its sum has not converged there)"""
    rows = []
    for x in XS:
        r = dict(x=x)
        for K, J in Js.items():
            u, z, d = closed(J, x)
            r[f"u"] = float(u)
            r[f"absz"] = float(abs(z))
            r[f"re_K{K}"] = mp.nstr(mp.re(d), 20)
            r[f"rho_K{K}"] = mp.nstr(mp.im(d), 20)
            sm, last, big = tail_size(J, z)
            r[f"last_cut_K{K}"] = float(last / sm)
            z1 = cc.Formula(J).zeta(cc.cplx(x, "1"))[2]
            sm1, last1, big1 = tail_size(J, z1)
            r[f"absz_im1"] = float(abs(z1))
            r[f"last_im1_K{K}"] = float(last1 / sm1)
        r["spread"] = mp.nstr(abs(mp.mpf(r["rho_K56"]) - mp.mpf(r["rho_K48"])), 6)
        rows.append(r)
    return rows


def main():
    mp.mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs")
    ap.add_argument("out")
    ap.add_argument("--mutate", default=None, choices=list(CONTROLS))
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    cc, Js = load_inputs(a.inputs)
    os.makedirs(a.out, exist_ok=True)
    if a.selftest:
        base = run_checks(cc, Js, a.inputs, None)
        bad = [c["name"] for c in base if not c["ok"]]
        print("unmutated:", {c["name"]: c["ok"] for c in base})
        for mut, name in CONTROLS.items():
            res = {c["name"]: c["ok"] for c in run_checks(cc, Js, a.inputs, mut)}
            fired = not res[name]
            print(f"--mutate={mut}: {res}  {'fires ' + name if fired else 'DOES NOT FIRE ' + name}")
            if not fired:
                bad.append(f"control {mut}")
        print("SELFTEST", "FAIL: " + ", ".join(bad) if bad else "PASS")
        sys.exit(1 if bad else 0)
    res = run_checks(cc, Js, a.inputs, a.mutate)
    tab = table(cc, Js)
    for c in res:
        print(f"{c['name']}: {'PASS' if c['ok'] else 'FAIL'}  {c['rule']}")
    print(f"{'x':>6} {'u':>8} {'Re Delta_f K48':>22} {'rho K48':>22} {'rho K56':>22} {'|K56-K48|':>10} {'last/sum cut 48 56':>22} {'|zeta| at x+1i':>14} {'last/sum x+1i 48 56':>22}")
    for r in tab:
        print(f"{r['x']:>6} {r['u']:>8.4f} {r['re_K48'][:22]:>22} {r['rho_K48'][:22]:>22} {r['rho_K56'][:22]:>22} {r['spread']:>10} "
              f"{r['last_cut_K48']:>10.2e} {r['last_cut_K56']:>10.2e} {r['absz_im1']:>14.4f} {r['last_im1_K48']:>10.2e} {r['last_im1_K56']:>10.2e}")
    tag = f"_mutate_{a.mutate}" if a.mutate else ""
    json.dump(dict(mutate=a.mutate, mpmath=mp.__version__, checks=res, table=tab), open(os.path.join(a.out, f"step1_jump{tag}.json"), "w"), indent=1)
    sys.exit(0 if all(c["ok"] for c in res) else 1)


if __name__ == "__main__":
    main()
