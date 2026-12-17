"""Fit the data's sigma_0..sigma_22 at w = 1.09, 1.10, 1.11 with a family of rich_family.py, node by node (issue #434).

    python3 fit_rich.py KIND <dir with I82-win2's sigF_w1.09/1.10/1.11_K45_J1500_p1280.json> [--starts 40] [--seed 7]
        [--out rich_fit_KIND.json]

KIND is arc3, cubic, arc2 or cubic3 (rich_family.KINDS).  The model is fit_arc.py's (#214) with more freedom: c_n = n! sigma_n
is a sum over arcs of the moments of s^{al-1} (1-s)^{be-1} (e0 + ... + ed s^d) / B(al, be) along
gamma(s) = za + s (zp - za) + kap s (1 - s) + mu s^2 (1 - s).
Fit.  Variable projection (Golub & Pereyra, SIAM J. Numer. Anal. 10, 413 (1973)), as in fit_arc.py: the e's by
weighted linear least squares (weights 1/|c_n|, row n = 0 weighted 1e4), the nonlinear parameters by
Levenberg-Marquardt (scipy).  Starts at w = 1.10: #214's arc fit at 1.10 (arc_fit.json, its A) with each new parameter
0, the same with random perturbations, and random starts drawn as in fit_arc.py (numpy seed --seed); for arc2 the
second arc is drawn at random beside the first.  The best start by cost is then continued to 1.09 and 1.11 from the
1.10 solution.  Then, by default (--joint 1), one joint fit of the three nodes with every nonlinear parameter linear in
w, p(w) = pA + pB (w - 1.10)/0.01, and the e's still projected out at each node: per-node fits of these families
jump between nodes (their parameters are poorly determined), so a family built from them is not smooth in w (#434).
Its starts are the 8 best 1.10 solutions, each with pB from the per-node continuation and with pB = 0; the best by
cost is kept.  --joint 0 keeps the per-node fits.  Double precision; rich_family.py evaluates the fitted family to any
precision and is the authority on the fit error.  Writes the per-node parameters and the double-precision
|log(c_model/c_data)| per n and node.
"""
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fit_arc  # noqa: E402
import rich_family  # noqa: E402

WS = ["1.09", "1.10", "1.11"]
N = fit_arc.N


def unpack(th, arcs):
    """real vector -> per arc complex nonlinear parameters (dict)"""
    out, i = [], 0
    for gdeg, _ in arcs:
        names = rich_family.nonlinear_names(gdeg)
        out.append({k: complex(th[i + 2 * j], th[i + 2 * j + 1]) for j, k in enumerate(names)})
        i += 2 * len(names)
    return out


def pack(ps, arcs):
    v = []
    for p, (gdeg, _) in zip(ps, arcs):
        for k in rich_family.nonlinear_names(gdeg):
            v += [p[k].real, p[k].imag]
    return np.array(v)


def arc_design(p, gdeg, d):
    """A[n, m] = sum_k [s^k] gamma^n (al)_{k+m}/(al+be)_{k+m}, n < N, m <= d"""
    g = np.array(rich_family.gamma_poly(p, gdeg), complex)
    al, be = p["al"], p["be"]
    K = gdeg * (N - 1) + d + 2
    pr = np.ones(K, complex)
    for k in range(1, K):
        pr[k] = pr[k - 1] * (al + k - 1) / (al + be + k - 1)
    A = np.zeros((N, d + 1), complex)
    P = np.array([1.0 + 0j])
    for n in range(N):
        for m in range(d + 1):
            A[n, m] = np.sum(P * pr[m:m + len(P)])
        P = np.convolve(P, g)
    return A


def design(th, arcs):
    return np.hstack([arc_design(p, gdeg, d) for p, (gdeg, d) in zip(unpack(th, arcs), arcs)])


def solve_e(th, arcs, c):
    A = design(th, arcs)
    W = fit_arc.weights(c)
    e, *_ = np.linalg.lstsq(A * W[:, None], c * W, rcond=None)
    return A, e


def node_res(th, arcs, c):
    A, e = solve_e(th, arcs, c)
    r = (A @ e - c) * fit_arc.weights(c)
    if not np.all(np.isfinite(r)):
        return np.full(2 * N, 1e6)
    return np.concatenate([r.real, r.imag])


def lm(th, arcs, c, nfev=6000):
    return least_squares(node_res, th, args=(arcs, c), method="lm", xtol=1e-15, ftol=1e-15, max_nfev=nfev)


def random_arc(rng, gdeg):
    """fit_arc.py's random start for one arc (mu, if any, small)"""
    z = {"za": complex(rng.uniform(0.5, 1.1), rng.uniform(-0.2, 0.3)),
         "zp": complex(rng.uniform(1.4, 1.8), rng.uniform(0.9, 1.3)),
         "kap": complex(rng.normal(0, 0.6), rng.normal(0, 0.6)),
         "al": complex(rng.uniform(0.5, 4), rng.normal(0, 2)),
         "be": complex(rng.uniform(1, 9), rng.normal(0, 3))}
    if gdeg == 3:
        z["mu"] = complex(rng.normal(0, 0.3), rng.normal(0, 0.3))
    return z


def starts(kind, rng, n):
    arcs = rich_family.KINDS[kind]["arcs"]
    arc = fit_arc_start()
    out = []
    base = []
    for gdeg, _ in arcs:
        a = dict(arc)
        if gdeg == 3:
            a["mu"] = 0j
        base.append(a)
    if len(arcs) == 1:
        out.append(("arc214", base))
    for i in range(n):
        if i % 2 == 0:
            ps = []
            for j, (a, (gdeg, _)) in enumerate(zip(base, arcs)):
                if j == 0:
                    ps.append({k: v + complex(rng.normal(0, 0.03), rng.normal(0, 0.03)) * (abs(v) + 0.1)
                               for k, v in a.items()})
                else:
                    ps.append(random_arc(rng, gdeg))
            out.append((f"arc214+perturbed {i}", ps))
        else:
            out.append((f"random {i}", [random_arc(rng, gdeg) for gdeg, _ in arcs]))
    return out


def fit_arc_start():
    f = json.load(open(os.path.join(HERE, "arc_fit.json")))
    return {k: complex(*f["A"][k]) for k in ["za", "zp", "kap", "al", "be"]}


def log_ratio(th, arcs, c):
    A, e = solve_e(th, arcs, c)
    return np.abs(np.log(A @ e / c)), e


TS = {"1.09": -1.0, "1.10": 0.0, "1.11": 1.0}


def joint_res(p, arcs, C):
    """the three nodes' residuals, the nonlinear parameters linear in w (p = [pA, pB]), the e's per node"""
    n = len(p) // 2
    return np.concatenate([node_res(p[:n] + TS[w] * p[n:], arcs, C[w]) for w in WS])


def fit(kind, D, nstart=40, seed=7, log=print, joint=True):
    arcs = rich_family.KINDS[kind]["arcs"]
    C = {w: fit_arc.load_c(D, w) for w in WS}
    rng = np.random.RandomState(seed)
    best, tried, good = None, [], []
    t0 = time.time()
    for name, ps in starts(kind, rng, nstart):
        try:
            r = lm(pack(ps, arcs), arcs, C["1.10"])
        except Exception as ex:  # noqa: BLE001
            tried.append({"start": name, "error": str(ex)})
            continue
        lr = log_ratio(r.x, arcs, C["1.10"])[0][1:].max() if np.isfinite(r.cost) else float("inf")
        tried.append({"start": name, "cost": float(r.cost), "max_log_ratio": float(lr), "nfev": int(r.nfev)})
        log(f"  start {name}: cost {r.cost:.3e}, max |log ratio| n = 1..22 {lr:.2e}, nfev {r.nfev} "
            f"[{time.time() - t0:.0f}s]")
        if np.isfinite(r.cost) and (best is None or r.cost < best.cost):
            best = r
        if np.isfinite(r.cost):
            good.append(r)
    per = {"1.10": best.x}
    for w in ["1.09", "1.11"]:
        per[w] = lm(best.x, arcs, C[w]).x
    out = {"kind": kind, "model": rich_family.__doc__.split("\n\n")[1].strip(), "seed": seed, "nstart": nstart,
           "joint": joint, "nodes": {}, "max_abs_log_ratio_n1_22": {}, "starts_at_1.10": tried}
    if joint:
        jbest, jtried = None, []
        for i, r in enumerate(sorted(good, key=lambda r: r.cost)[:8]):
            cont = [lm(r.x, arcs, C[w]).x for w in ["1.09", "1.11"]]
            for name, pB in [("continuation", (cont[1] - cont[0]) / 2), ("zero", np.zeros_like(r.x))]:
                j = least_squares(joint_res, np.concatenate([r.x, pB]), args=(arcs, C), method="lm", xtol=1e-15,
                                  ftol=1e-15, max_nfev=20000)
                n = len(r.x)
                lrs = [log_ratio(j.x[:n] + TS[w] * j.x[n:], arcs, C[w])[0][1:].max() for w in WS]
                jtried.append({"start": f"1.10 solution {i}, pB {name}", "cost": float(j.cost),
                               "max_log_ratio": [float(x) for x in lrs]})
                log(f"  joint start {i} pB {name}: cost {j.cost:.3e}, max |log ratio| per node "
                    + " ".join(f"{x:.2e}" for x in lrs) + f" [{time.time() - t0:.0f}s]")
                if np.isfinite(j.cost) and (jbest is None or j.cost < jbest.cost):
                    jbest = j
        n = len(jbest.x) // 2
        per = {w: jbest.x[:n] + TS[w] * jbest.x[n:] for w in WS}
        out["joint_starts"] = jtried
    for w in WS:
        lr, e = log_ratio(per[w], arcs, C[w])
        ps = unpack(per[w], arcs)
        k = 0
        node = []
        for p, (gdeg, d) in zip(ps, arcs):
            a = {n: [p[n].real, p[n].imag] for n in rich_family.nonlinear_names(gdeg)}
            a["e"] = [[x.real, x.imag] for x in e[k:k + d + 1]]
            k += d + 1
            node.append(a)
        out["nodes"][w] = {"arcs": node, "abs_log_ratio": [float(x) for x in lr]}
        out["max_abs_log_ratio_n1_22"][w] = float(lr[1:].max())
    return out


if __name__ == "__main__":
    argv = sys.argv[1:]
    opt = {"starts": "40", "seed": "7", "joint": "1"}
    for key in ["starts", "seed", "out", "joint"]:
        if f"--{key}" in argv:
            i = argv.index(f"--{key}")
            opt[key] = argv[i + 1]
            del argv[i:i + 2]
    kind, D = argv[0], argv[1]
    outp = opt.get("out", rich_family.fit_path(kind))
    res = fit(kind, D, int(opt["starts"]), int(opt["seed"]), joint=opt["joint"] == "1")
    for w in WS:
        lr = res["nodes"][w]["abs_log_ratio"]
        print(f"w {w}: max |log(c_model/c_data)|, n = 1..22: {res['max_abs_log_ratio_n1_22'][w]:.2e}; n = 0: "
              f"{lr[0]:.1e}; per n " + " ".join(f"{x:.1e}" for x in lr[1:]))
        for j, a in enumerate(res["nodes"][w]["arcs"]):
            print(f"  arc {j}: " + ", ".join(f"{k} {complex(*v):.6f}" for k, v in a.items() if k != "e")
                  + "; e " + ", ".join(f"{complex(*x):.6f}" for x in a["e"]))
    json.dump(res, open(outp, "w"), indent=1)
