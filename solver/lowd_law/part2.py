"""#1201: which law does Delta follow as eps = D - 3 -> 0?  Rules: PROTOCOL.md (Part 2).

    part2.py real      --windows 0.05,0.1,0.2,0.4,0.7 --errmodel C --out results/p2/real_C.json [--mutate none|swap|noerr]
    part2.py planted   --window 0.2 --errmodel C --nreal 100 --out results/p2/planted_0.2_C.json
    part2.py selftest
"""
import argparse
import csv
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fitlib  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = os.environ.get("LOWD_TABLE", os.path.join(os.path.dirname(HERE), "results", "delta_table.csv"))
P_BOUNDS, Q_BOUNDS = (0.02, 1.2), (0.05, 1.2)
FAM_CLASS = {"F": "finite", "Q": "finite", "L": "finite", "P": "power"}
KS = {"F": range(2, 9), "P": range(0, 7), "Q": range(0, 6), "L": range(2, 9)}


def load(window, errmodel, mutate="none"):
    rows = [r for r in csv.DictReader(open(TABLE)) if float(r["D"]) - 3.0 <= window + 1e-12]
    rows.sort(key=lambda r: float(r["D"]))
    eps = np.array([float(r["D"]) - 3.0 for r in rows])
    y = np.array([float(r["Delta"]) for r in rows])
    sig = np.array([float(r["sigma_" + errmodel]) for r in rows])
    if mutate == "swap":
        i, j = [int(np.argmin(np.abs(eps - (d - 3.0)))) for d in (3.0475, 3.0625)]
        y[i], y[j] = y[j], y[i]
    if mutate == "noerr":
        sig = np.full_like(sig, 1e-6)
    if mutate.startswith("sigpow:"):   # sigpow:<a>:<s>, sigma_i = s (eps_i / window)^a
        _, a_, s_ = mutate.split(":")
        sig = float(s_) * (eps / window) ** float(a_)
    return eps, y, sig


def design(fam, K, j=None, scale=1.0):
    """design(theta, eps); theta = p for P, q for Q, unused otherwise.  eps is scaled by `scale` (the window's eps_max)"""
    if fam == "F":
        return lambda th, e: np.column_stack([(e / scale) ** (k / 2) for k in range(K + 1)])
    if fam == "L":
        return lambda th, e: np.column_stack([(e / scale) ** (k / 2) for k in range(K + 1)] + [(e / scale) ** (j / 2) * np.log(e / scale)])
    if fam == "P":
        return lambda th, e: np.column_stack([(e / scale) ** (th + k) for k in range(K + 1)])
    if fam == "Q":
        return lambda th, e: np.column_stack([np.ones_like(e)] + [(e / scale) ** (th + k) for k in range(K + 1)])
    raise ValueError(fam)


def n_params(fam, K):
    return {"F": K + 1, "L": K + 2, "P": K + 2, "Q": K + 3}[fam]


def fit_family(fam, K, j, eps, y, sig, scale, backend="f64", loo="hat"):
    des = design(fam, K, j, scale)
    p = n_params(fam, K)
    if len(eps) - p < 3:
        return None
    try:
        if fam in ("F", "L"):
            f = fitlib.fit_fixed(des, 0.0, eps, y, sig, backend)
            lo = f.loo_hat
            if loo == "refit":
                lo = f.loo_hat  # linear: the hat-matrix value is the exact leave-one-out
        else:
            bounds = P_BOUNDS if fam == "P" else Q_BOUNDS
            f = fitlib.fit_profile(des, bounds, eps, y, sig, backend)
            lo = f.loo_hat if loo == "hat" else fitlib.loo_refit(des, bounds, eps, y, sig, f, backend)
    except Exception:
        return None
    return dict(fam=fam, K=K, j=j, theta=f.theta, coef=[float(c) for c in f.coef], chi2=f.chi2, n=f.n, p=p, loo=lo, cond=f.cond,
                cov_diag=[float(v) for v in np.diag(f.cov)])


def predict(rec, e, scale):
    des = design(rec["fam"], rec["K"], rec["j"], scale)
    e = np.atleast_1d(np.asarray(e, float))
    if rec["fam"] in ("P",):
        with np.errstate(divide="ignore", invalid="ignore"):
            return des(rec["theta"], np.maximum(e, 1e-300)) @ np.array(rec["coef"]) * (e > 0)
    if rec["fam"] == "L":
        ee = np.maximum(e, 1e-300)
        return des(rec["theta"], ee) @ np.array(rec["coef"]) * (e > 0) + np.array(rec["coef"])[0] * (e <= 0)
    if rec["fam"] == "Q":
        ee = np.maximum(e, 1e-300)
        return np.where(e > 0, des(rec["theta"], ee) @ np.array(rec["coef"]), rec["coef"][0])
    return des(rec["theta"], e) @ np.array(rec["coef"])


def analyze(eps, y, sig, scale, backend="f64", loo="hat", fams=("F", "P", "Q", "L")):
    allr = []
    for fam in fams:
        for K in KS[fam]:
            if fam == "L":
                for j in (1, 2, 3, 4):
                    r = fit_family(fam, K, j, eps, y, sig, scale, backend, loo)
                    if r:
                        allr.append(r)
            else:
                r = fit_family(fam, K, None, eps, y, sig, scale, backend, loo)
                if r:
                    allr.append(r)
    return allr


def best_by_family(allr):
    out = {}
    for r in allr:
        if r["fam"] not in out or r["loo"] < out[r["fam"]]["loo"]:
            out[r["fam"]] = r
    return out


def verdict(best, ratio=0.5):
    fin = min((best[f]["loo"] for f in ("F", "Q", "L") if f in best), default=np.inf)
    pw = best["P"]["loo"] if "P" in best else np.inf
    if fin <= ratio * pw:
        return "finite", fin, pw
    if pw <= ratio * fin:
        return "power", fin, pw
    return "undecided", fin, pw


def planted_window(window, errmodel, nreal, seed0=7000, truths=("F", "P", "Q"), backend_real="dd"):
    eps, y, sig = load(window, errmodel)
    scale = window
    allr = analyze(eps, y, sig, scale, backend_real, "hat")
    best = best_by_family(allr)
    out = dict(window=window, errmodel=errmodel, n=len(eps), real_best={f: {k: v for k, v in r.items() if k != "cov_diag"} for f, r in best.items()},
               confusion={}, extra={})
    rng = np.random.default_rng(seed0)
    for T in truths:
        if T not in best:
            continue
        base = best[T]
        yb = predict(base, eps, scale)
        conf = {"finite": 0, "power": 0, "undecided": 0}
        fits_F, fits_P = [], []
        for r in range(nreal):
            yy = yb + sig * rng.standard_normal(len(eps))
            al = analyze(eps, yy, sig, scale, "f64", "hat")
            bb = best_by_family(al)
            v, _, _ = verdict(bb)
            conf[v] += 1
            fits_F.append(bb.get("F"))
            fits_P.append(bb.get("P"))
        out["confusion"][T] = dict(conf, n=nreal, truth_class=FAM_CLASS[T])
        out["confusion"][T]["rate"] = conf[FAM_CLASS[T]] / nreal
    return out


def decisive_eps(bestF, bestP, scale, eps_min, thr=1e-5):
    """largest eps below eps_min (scan) with |F - P| >= thr; and the difference at a list of eps"""
    grid = np.concatenate([np.geomspace(1e-4, eps_min, 400)])
    d = np.abs(predict(bestF, grid, scale) - predict(bestP, grid, scale))
    ok = grid[d >= thr]
    return (float(ok.max()) if len(ok) else None), {float(e): float(dd) for e, dd in zip(grid[::40], d[::40])}


def real(windows, errmodel, mutate, out):
    res = {}
    for w in windows:
        eps, y, sig = load(w, errmodel, mutate)
        allr = analyze(eps, y, sig, w, "dd", "hat")
        allr_refit = analyze(eps, y, sig, w, "dd", "refit", fams=("P", "Q"))
        best_hat = best_by_family(allr)
        # refit LOO for the nonlinear families, hat for the linear ones (exact)
        best = dict(best_hat)
        for fam in ("P", "Q"):
            rr = [r for r in allr_refit if r["fam"] == fam]
            if rr:
                best[fam] = min(rr, key=lambda r: r["loo"])
        v, fin, pw = verdict(best)
        v_hat, fin_h, pw_h = verdict(best_hat)
        eps_min = eps.min()
        dec, dtab = (None, None)
        if "F" in best and "P" in best:
            dec, dtab = decisive_eps(best["F"], best["P"], w, eps_min)
        rec = dict(window=w, n=len(eps), errmodel=errmodel, verdict=v, score_finite=fin, score_power=pw, verdict_hat=v_hat,
                   best={f: {k: vv for k, vv in r.items() if k != "cov_diag"} for f, r in best.items()},
                   table=[{k: vv for k, vv in r.items() if k not in ("coef", "cov_diag")} for r in allr],
                   decisive_eps=dec, d_table=dtab,
                   pred={f: {str(D): float(predict(r, D - 3.0, w)[0]) for D in (3.02, 3.01, 3.0)} for f, r in best.items()})
        res[str(w)] = rec
        print(f"window {w} n {len(eps)} {errmodel} verdict {v} finite {fin:.3g} power {pw:.3g} best K:",
              {f: (r['K'], r.get('j'), round(r['theta'], 4) if f in 'PQ' else None, round(r['loo'], 3)) for f, r in best.items()},
              "pred3.02", {f: round(rec['pred'][f]['3.02'], 4) for f in rec['pred']}, "decisive eps", dec, flush=True)
    if out:
        json.dump(res, open(out, "w"), indent=1)
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("--windows", default="0.05,0.1,0.2,0.4,0.7")
    ap.add_argument("--window", type=float, default=0.2)
    ap.add_argument("--errmodel", default="C")
    ap.add_argument("--nreal", type=int, default=100)
    ap.add_argument("--mutate", default="none")
    ap.add_argument("--out", default=None)
    a, _unk = ap.parse_known_args()
    t0 = time.time()
    if a.cmd == "real":
        real([float(v) for v in a.windows.split(",")], a.errmodel, a.mutate, a.out)
    elif a.cmd == "planted":
        o = planted_window(a.window, a.errmodel, a.nreal)
        o["wall_s"] = time.time() - t0
        json.dump(o, open(a.out, "w"), indent=1)
        print(json.dumps(o["confusion"]))
    elif a.cmd == "selftest":
        # planted finite-limit truth: Delta0 + 1.1 sqrt(eps) - 0.5 eps ... ; the machinery must recover Delta0 and not call it a power law
        rng = np.random.default_rng(3)
        eps, y0, sig = load(0.2, "C")
        truth = 1.7 + 1.45 * np.sqrt(eps) + 0.3 * eps - 2.0 * eps ** 1.5 + 1.0 * eps ** 2
        y = truth + sig * rng.standard_normal(len(eps))
        al = analyze(eps, y, sig, 0.2, "f64", "hat")
        b = best_by_family(al)
        print({f: (r["K"], r["loo"]) for f, r in b.items()}, verdict(b))
        print("recovered Delta0:", b["F"]["coef"][0], "truth 1.7")


# ------------------------------------------------------------------ the extra converged point and the predictions' spread (PROTOCOL.md Part 2)
def extra_point(window, errmodel, nreal, out, seed0=9000, thr=1e-5, pt_err=1e-6):
    eps, y, sig = load(window, errmodel)
    allr = analyze(eps, y, sig, window, "dd", "hat")
    best = best_by_family(allr)
    dec, _ = decisive_eps(best["F"], best["P"], window, eps.min(), thr)
    eps_x = dec if dec is not None else eps.min()
    rec = dict(window=window, errmodel=errmodel, eps_decisive=dec, eps_x=eps_x, truths={})
    rng = np.random.default_rng(seed0)
    for T, W in (("F", "P"), ("P", "F")):
        base = best[T]
        yb = predict(base, eps, window)
        yt = float(predict(base, np.array([eps_x]), window)[0])
        z, pred = [], {D: [] for D in (3.02, 3.01, 3.0)}
        for r in range(nreal):
            yy = yb + sig * rng.standard_normal(len(eps))
            al = analyze(eps, yy, sig, window, "f64", "hat", fams=(T, W))
            bb = best_by_family(al)
            if T not in bb or W not in bb:
                continue
            ypt = yt + pt_err * rng.standard_normal()
            pr, pw = float(predict(bb[T], np.array([eps_x]), window)[0]), float(predict(bb[W], np.array([eps_x]), window)[0])
            z.append((abs(ypt - pw) - abs(ypt - pr)) / pt_err)
            for D in pred:
                pred[D].append(float(predict(bb[T], np.array([D - 3.0]), window)[0]))
        z = np.array(z)
        rec["truths"][T] = dict(n=len(z), frac_z_ge_10=float(np.mean(z >= 10)) if len(z) else None, z_median=float(np.median(z)) if len(z) else None,
                                pred_sd={str(D): float(np.std(v)) for D, v in pred.items() if v},
                                pred_mean={str(D): float(np.mean(v)) for D, v in pred.items() if v},
                                base_pred={str(D): float(predict(base, np.array([D - 3.0]), window)[0]) for D in pred})
    json.dump(rec, open(out, "w"), indent=1)
    print(json.dumps(rec)[:600])
    return rec


if __name__ == "__main__":
    _ap = argparse.ArgumentParser()
    _ap.add_argument("cmd")
    _ap.add_argument("--window", type=float, default=0.05)
    _ap.add_argument("--errmodel", default="C")
    _ap.add_argument("--nreal", type=int, default=100)
    _ap.add_argument("--out", default=None)
    _k, _ = _ap.parse_known_args()
    if _k.cmd == "extra":
        extra_point(_k.window, _k.errmodel, _k.nreal, _k.out)


# ------------------------------------------------------------------ identification with one extra converged point (error 1e-6) at eps_x
def planted_with_point(window, errmodel, eps_xs, nreal, out, seed0=12000, pt_err=1e-6, truths=("F", "P", "Q")):
    eps, y, sig = load(window, errmodel)
    allr = analyze(eps, y, sig, window, "dd", "hat")
    best = best_by_family(allr)
    rec = dict(window=window, errmodel=errmodel, pt_err=pt_err, nreal=nreal, rows={})
    for T in truths:
        if T not in best:
            continue
        base = best[T]
        yb = predict(base, eps, window)
        for ex in eps_xs:
            rng = np.random.default_rng(seed0 + int(1e6 * ex) + ord(T))
            e2 = np.append(eps, ex)
            s2 = np.append(sig, pt_err)
            yt = float(predict(base, np.array([ex]), window)[0])
            conf = {"finite": 0, "power": 0, "undecided": 0}
            for r in range(nreal):
                yy = np.append(yb + sig * rng.standard_normal(len(eps)), yt + pt_err * rng.standard_normal())
                al = analyze(e2, yy, s2, window, "f64", "hat")
                v, _, _ = verdict(best_by_family(al))
                conf[v] += 1
            rec["rows"][f"{T}|{ex:g}"] = dict(conf, truth_class=FAM_CLASS[T], rate=conf[FAM_CLASS[T]] / nreal)
            print(window, T, ex, rec["rows"][f"{T}|{ex:g}"], flush=True)
    json.dump(rec, open(out, "w"), indent=1)
    return rec


if __name__ == "__main__":
    _ap2 = argparse.ArgumentParser()
    _ap2.add_argument("cmd")
    _ap2.add_argument("--window", type=float, default=0.05)
    _ap2.add_argument("--errmodel", default="C")
    _ap2.add_argument("--nreal", type=int, default=100)
    _ap2.add_argument("--eps_x", default="0.025,0.02,0.015,0.01,0.005,0.002")
    _ap2.add_argument("--out", default=None)
    _k2, _ = _ap2.parse_known_args()
    if _k2.cmd == "withpoint":
        planted_with_point(_k2.window, _k2.errmodel, [float(v) for v in _k2.eps_x.split(",")], _k2.nreal, _k2.out)


# ------------------------------------------------------------------ Amendment 4: plants with P at a fixed p (the proposed law)
def planted_P_fixed(window, errmodel, p_fixed, nreal, out, seed0=15000):
    eps, y, sig = load(window, errmodel)
    best = None
    for K in range(0, 7):
        if len(eps) - (K + 1) < 3:
            continue
        des = design("P", K, None, window)
        f = fitlib.fit_fixed(des, p_fixed, eps, y, sig, "dd")
        if best is None or f.loo_hat < best[0]:
            best = (f.loo_hat, K, f.coef, f.chi2)
    loo, K, coef, chi2 = best
    des = design("P", K, None, window)
    yb = des(p_fixed, eps) @ coef
    rng = np.random.default_rng(seed0 + int(1000 * p_fixed))
    conf = {"finite": 0, "power": 0, "undecided": 0}
    recs = []
    for r in range(nreal):
        yy = yb + sig * rng.standard_normal(len(eps))
        al = analyze(eps, yy, sig, window, "f64", "hat")
        bb = best_by_family(al)
        v, fin, pw = verdict(bb)
        conf[v] += 1
        recs.append(dict(v=v, p_hat=bb["P"]["theta"] if "P" in bb else None, loo_fin=fin, loo_pow=pw))
    rec = dict(window=window, errmodel=errmodel, p_fixed=p_fixed, K=K, real_chi2_at_p=chi2, nreal=nreal, conf=conf, rate_power=conf["power"] / nreal,
               p_hat_median=float(np.median([r["p_hat"] for r in recs if r["p_hat"] is not None])))
    json.dump(rec, open(out, "w"), indent=1)
    print(json.dumps(rec), flush=True)
    return rec


if __name__ == "__main__":
    _ap3 = argparse.ArgumentParser()
    _ap3.add_argument("cmd")
    _ap3.add_argument("--window", type=float, default=0.05)
    _ap3.add_argument("--errmodel", default="C")
    _ap3.add_argument("--nreal", type=int, default=100)
    _ap3.add_argument("--p", type=float, default=0.15)
    _ap3.add_argument("--out", default=None)
    _k3, _ = _ap3.parse_known_args()
    if _k3.cmd == "plantedP":
        planted_P_fixed(_k3.window, _k3.errmodel, _k3.p, _k3.nreal, _k3.out)
