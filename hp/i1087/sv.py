#!/usr/bin/env python3
"""#1087: the weakest singular values of form S's Jacobian at a stored state, and Delta's gain, for the full solves at
D 263, 265.08 and 267 (a fold at 265.08 would send sigma_1 to 0 as sqrt(D* - D) and the gain to infinity).

The solver is the state's own: its D_str, M, nodes, kt, kc, ks, plan (segs), Moebius a (hmob) and kfreeze (--kfreeze
overrides: 3 with the state's own held field reads a held state's system). One octo-double LU (Solver.newton_s, the
form_s.py cond path, with the Moebius horizon set as release_ls sets it); Delta's gain sum |J^-T e_Delta| from it;
subspace iteration on (J^T J)^-1 (form_s.weakest) for the --w weakest singular values, each with its Delta share
|v_Delta|, its dominant p1 harmonic and its share in the horizon data.

    cd hp && python3 i1087/sv.py STATE.npz [STATE ...] [--w 6] [--iters 16] [--threads 2] [--kfreeze state|N]
        [--csv OUT.csv] [--mutate none|sigma]
    cd hp && python3 i1087/sv.py planted [--mutate none|sigma]

Checks (exit 1 when one fails): each sigma converged, the run at iters and at iters + 4 agreeing to 1e-3 relative.
planted: J = U diag(s) V^T of size 577 (form S's at M 32), s from 1e-6 to 1e6 with the four smallest 1e-6, 3e-6,
1e-5, 3e-5, solved through its factors; weakest must return them to 1e-6 relative. Control: --mutate=sigma reports every sigma
1.05 times too large; planted must then fail.
"""
import csv
import json
import os
import sys
import time

HP = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HP)
import numpy as np  # noqa: E402


def opts(argv, d):
    o, pos = dict(d), []
    i = 0
    while i < len(argv):
        if argv[i].startswith("--"):
            k = argv[i][2:]
            if "=" in k:
                k, v = k.split("=", 1)
            else:
                v = argv[i + 1]
                i += 1
            o[k] = v
        else:
            pos.append(argv[i])
        i += 1
    return pos, o


def weakest_np(solve, L, w, iters, w2=0):
    """form_s.weakest without the kernel import (the same algorithm), for the planted test on a machine without hp"""
    try:
        from form_s import weakest
        return weakest(solve, L, w, iters, w2)
    except ImportError:
        raise SystemExit("form_s.weakest is needed")


def cmd_planted(o):
    rng = np.random.default_rng(7)
    L = 577
    s = np.exp(rng.uniform(np.log(1e-4), np.log(1e6), L))
    s[:4] = [1e-6, 3e-6, 1e-5, 3e-5]
    U = np.linalg.qr(rng.standard_normal((L, L)))[0]
    V = np.linalg.qr(rng.standard_normal((L, L)))[0]
    # J = U diag(s) V^T, solved through its factors: accurate to float64 rounding, as the octo-double LU is for the real
    # Jacobians (np.linalg.solve on J itself loses cond(J) eps = 1e-4 and caps sigma_1 at 9e-6 relative)

    def solve(v, tr):
        return U @ ((V.T @ v) / s) if tr else V @ ((U.T @ v) / s)
    ws = weakest_np(solve, L, 6, int(o["iters"]))
    f = 1.05 if o["mutate"] == "sigma" else 1.0
    got = [f * sg for sg, _ in ws[:4]]
    err = max(abs(g - t) / t for g, t in zip(got, s[:4]))
    ok = err <= 1e-6
    print(f"planted: sigma_1..4 {', '.join(f'{g:.6e}' for g in got)} against 1e-6, 3e-6, 1e-5, 3e-5: largest relative "
          f"error {err:.1e}: {'PASS' if ok else 'FAIL'}{' (mutate sigma: must fail)' if f != 1.0 else ''}")
    return 0 if ok else 1


def one(path, o):
    import mpmath as mp
    from form_s import HeldS, held_field, make_solver_s, weakest
    from octo_corrector import delta_digits, load_o
    from pinning import band_coeffs
    z8, m = load_o(path)
    M, nodes = int(m["M"]), list(m["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D = mp.mpf(m.get("D_str", repr(m["D"])))
    kf = m.get("kfreeze") if o["kfreeze"] == "state" else int(o["kfreeze"])
    kw = dict(kt=int(m.get("kt", 36)), kc=int(m["kc"]), ks=int(m["ks"]), threads=int(o["threads"]), kfreeze=kf,
              segs=[list(map(float, g)) for g in m["segs"]], mob=float(m.get("hmob", 0.0) or 0.0))
    s = make_solver_s(D, M, nodes, **kw)
    sv = HeldS(s, M, K, held_field(z8, M)) if kf == 3 else s
    t0 = time.time()
    zz = [np.ascontiguousarray(p) for p in z8]
    F = sv.residual_s(zz)
    nF = float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max())
    _, _, pmin, pmax = s.newton_s(zz)
    t_lu = time.time() - t0
    L = s.size_s
    zero = np.zeros(L)

    def solve(v, tr):
        return np.asarray(s.olu_solve([np.ascontiguousarray(v)] + [zero] * 7, tr)[0])
    eD = np.zeros(L)
    eD[-1] = 1.0
    g = solve(eD, True)
    w, it = int(o["w"]), int(o["iters"])
    ws = weakest(solve, L, w, it, 0)
    ws2 = weakest(solve, L, w, it + 4, 0)
    f = 1.05 if o["mutate"] == "sigma" else 1.0
    conv = [abs(a[0] - b[0]) / b[0] for a, b in zip(ws, ws2)]
    hz0 = 2 * M + 3 * M * K
    rows = []
    for i, ((sg, x), c) in enumerate(zip(ws2, conv)):
        co = band_coeffs(x[:M], np.zeros(M), M, list(range(1, 2 * M, 2)))
        k = 2 * int(np.argmax([abs(a) + abs(b) for a, b in co])) + 1
        rows.append(dict(i=i + 1, sigma=f * float(sg), conv=float(c), delta_share=float(abs(x[-1])), p1_harm=k,
                         p1_norm=float(np.linalg.norm(x[:M])), horizon_norm=float(np.linalg.norm(x[hz0:-1]))))
    rec = dict(state=os.path.basename(path), D=mp.nstr(D, 20), M=M, kfreeze=kf, ks=kw["ks"], kc=kw["kc"], mob=kw["mob"],
               F=nF, Delta=delta_digits(z8, 40), gain=float(np.abs(g).sum()), gain_max=float(np.abs(g).max()),
               pmin=float(pmin), pmax=float(pmax), lu_s=round(t_lu, 1), s=round(time.time() - t0, 1),
               sigmas=rows, converged=all(c <= 1e-3 for c in conv), mutate=o["mutate"],
               utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
    print(f"{rec['state']}: D {rec['D']}, M {M}, kfreeze {kf}, ks {kw['ks']}, a {kw['mob']:g}: max|F| {nF:.2e}; Delta's "
          f"gain {rec['gain']:.4e}; pivots {pmin:.2e} .. {pmax:.2e}; LU {t_lu:.0f} s", flush=True)
    for r in rows:
        print(f"  sigma_{r['i']} {r['sigma']:.6e} (converged {r['conv']:.1e})  Delta share {r['delta_share']:.3f}  "
              f"p1 harmonic {r['p1_harm']} (|p1| {r['p1_norm']:.2e})  horizon {r['horizon_norm']:.2e}", flush=True)
    return rec


def main(argv):
    pos, o = opts(argv, dict(w="6", iters="16", threads="2", kfreeze="state", csv="", mutate="none", json=""))
    if pos and pos[0] == "planted":
        return cmd_planted(o)
    if not pos:
        print("no state given: sv.py STATE.npz [STATE ...] | planted")
        return 1
    recs = [one(p, o) for p in pos]
    if o["csv"]:
        new = not os.path.exists(o["csv"])
        with open(o["csv"], "a", newline="") as fh:
            fields = ["state", "D", "M", "kfreeze", "ks", "kc", "mob", "F", "Delta", "gain", "gain_max", "pmin", "pmax"] + \
                     [f"{k}{i}" for i in range(1, int(o["w"]) + 1) for k in ("sigma", "conv", "share", "harm")] + \
                     ["converged", "mutate", "s", "utc"]
            wr = csv.DictWriter(fh, fieldnames=fields)
            if new:
                wr.writeheader()
            for r in recs:
                row = {k: r[k] for k in fields if k in r}
                for x in r["sigmas"]:
                    row.update({f"sigma{x['i']}": x["sigma"], f"conv{x['i']}": x["conv"], f"share{x['i']}": x["delta_share"],
                                f"harm{x['i']}": x["p1_harm"]})
                wr.writerow(row)
    if o["json"]:
        with open(o["json"], "a") as fh:
            for r in recs:
                fh.write(json.dumps(r) + "\n")
    ok = all(r["converged"] for r in recs)
    print("checks: " + ("every sigma converged to 1e-3" if ok else "NOT every sigma converged (rerun with more --iters)"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
