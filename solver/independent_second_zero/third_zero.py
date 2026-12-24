"""The third and fourth zeros of the amplitude series S1 by lapl.py's approximants (issue #1326).

    python3 third_zero.py zero --data DIR[,DIR...] --nodes 1.18,1.19,1.20 --x0 19+0.1j [--bracket 1.18,1.20]
        [--ncoef 23[,27]] [--procs 4] [--cache DIR] [--out FILE.json] [--csv FILE.csv --label TEXT]
    python3 third_zero.py reproduce --data DIR --ref SECOND_ZERO.json [--mutate=noise:1e-9] [--procs 4]
    python3 third_zero.py planted --family kummer|arc --wp 1.187 [--ncoef 17,20,23,27] [--seeds 1,...,10]
        [--noise 1e-12] [--fit FIT.json] [--zero 3|4] [--mutate=wshift:0.005|noise:1e-6]
        (step 3: forecast.md's criteria; exit 1 when a seed fails them)
        --method da (zero and planted) replaces lapl.py's approximants by differential approximants, primary the
        second-order ones, admission rules A1, A3 and Z
    python3 third_zero.py fit --family kummer|arc --data DIR[,DIR] --nodes 1.18,1.19,1.20 [--ncoef 23] --out FIT.json
        (step 4: fit_kummer.py's and fit_arc.py's fits on new nodes, for planted --fit)
    python3 third_zero.py spread --json FILE.json  (the half-ranges against the number of coefficients, from zero's
        output for --ncoef 17,...,23 at 1.09,1.10,1.11, extrapolated to 23 and 27)
    python3 third_zero.py verdict --csv FILE.csv --label TEXT --ncoef 23 --w W --w_err E --A A --A_err E
        [--mutate=wshift:0.005]  (exit 0 same zero, 1 other, 2 when dw > 0.01 or undefined)

This is second_zero.py's estimator (#203, v2) with the nodes, the start x0 and the bracket as arguments; it does not
edit lapl.py or second_zero.py.  The approximants (lapl.qhp_extend, lapl.pade_extend), the admission rules
(lapl.admissible, with |x0| as its radius) and the Newton zero (lapl.find_zero, rejected farther than 1.5 from x0) are
lapl.py's.  "n coefficients" means sigma_0..sigma_{n-1}.  With N the longest common number of coefficients at the nodes
(or --ncoef):
  primary   qhp approximants that use N-2, N-1 or N coefficients, pooled (second_zero.py's primary at N = 23);
  qhp<n>    the qhp approximants that use exactly n coefficients; pade, pade<n> the same for the linear Pade sums.
The domb-sykes radius of rule A2 is lapl's, from the last three of the N coefficients.  The degrees are lapl's 5..9 for
19 <= p+q+r <= 22 (21 to 24 coefficients) and m-2..m+2, m = round((p+q+r)/3), outside that; Pade [L/M] takes L from 8
for L+M >= 20 and from max(4, (L+M)//2 - 3) below.

Per node x1 is the median (real and imaginary parts) over the admitted set and +- is half its range.  With three nodes
the crossing w* is the root in the bracket of the quadratic in w through the three medians of Im x1.  Its envelope is the
roots over the 8 shifts of the medians by +- their half-ranges, and dw = max |envelope end - w*|.  x* is the quadratic
through the medians of Re x1 at w*, dx the largest half-range of Re x1 over the nodes, and A = sqrt(x*).  All +- are
spreads over approximant choices, not error bounds.

--method da uses differential approximants (Guttmann and Joyce 1972, J. Phys. A 5, L81), sum_k P_k(t) theta^k F = R(t)
with theta = t d/dt: second order and homogeneous (primary), first order with R (the cross-check set da1).

I82-win2, I1326-win2-s1z and the other data folders named below are in the raw-data repository
(git clone https://github.com/nmoinvaz/choptuik-large-d-raw); give their paths there.

third_zero_results.csv is the estimator on data, one row per set and node.  Labels kK_* are the first n = (K+1)/2
coefficients of I1326-win2-s1z's runs (omega/omega_inf 1.18, 1.19, 1.20), with DIR that folder, stored_third_* the
third zero on the stored nodes, and fourth_* the stored nodes of I82-win2 searched for the fourth zero:
    python3 third_zero.py zero --data I82-win2 --nodes 1.09,1.10,1.11 --x0 18.3+1.1j --bracket 1.09,1.3 \
        --ncoef 17,18,19,20,21,22,23 --csv third_zero_results.csv --label stored_third_23
    python3 third_zero.py zero --data T155-win2,T153-macm3,I82-win2 --nodes 1.06,1.08,1.09,1.10,1.11,1.12,1.14 \
        --x0 18.3+1.1j --bracket 1.06,1.14 --ncoef 17 --csv third_zero_results.csv --label stored_third_17
    python3 third_zero.py zero --data DIR --nodes 1.18,1.19,1.20 --x0 19+0.1j --ncoef 17 --csv third_zero_results.csv \
        --label k33_x0_19+0.1j          (and x0 18.7, 19.3; --method da labels k33_da_x0_*, also x0 19.6)
    python3 third_zero.py zero --data DIR --nodes 1.09,1.10,1.11 --x0 22.07+3.12j --ncoef 23 --bracket 1.09,1.40 \
        --csv third_zero_results.csv --label fourth_x0_22.07+3.12j          (and x0 22.2+2.2j)
The planted rows labelled kK_* are the planted runs below with --fit FIT.json and --ncoef n, FIT from
    python3 third_zero.py fit --family kummer|arc --data DIR --ncoef n --out FIT.json
with --family arcq on the arc's fit.  x0 is 19+0.1j for the arc and 19.6+0j for the refitted Kummer family and arcq;
the k45_*_kummer_x0_19_* rows repeat the Kummer family from 19+0.1j, its zero at 23 coefficients being out of 19.6's
reach.  The comparison with the solves' limit (I1326-win2-s1z/README.md) is
    python3 third_zero.py verdict --csv third_zero_results.csv --label k45_da_x0_19+0.1j --ncoef 23 \
        --w 1.186670 --w_err 1e-6 --A 4.365166 --A_err 6e-6          (--mutate=wshift:0.005 must give OTHER, exit 1)

third_zero_planted.csv is step 3, one row per run and number of coefficients: x0 19+0.1j, and for each family
    python3 third_zero.py planted --family kummer --wp 1.187 --csv third_zero_planted.csv --label kummer_in
    python3 third_zero.py planted --family kummer --wp 1.23 --csv third_zero_planted.csv --label kummer_out
and the mutations, each of which must fail:
    python3 third_zero.py planted --family kummer --wp 1.187 --mutate=wshift:0.005 --ncoef 23,27 --seeds 1,2,3 \
        --csv third_zero_planted.csv --label kummer_mut_wshift     (and --mutate=noise:1e-6, label kummer_mut_noise)
The differential approximants' rows (labels da_*) are the same runs with --method da for the families kummer and arc
(x0 19+0.1j) and arcq (x0 19.6+0j), w_p 1.187 and 1.23, and the mutations with --ncoef 17,23 --seeds 1,2,3, e.g.
    python3 third_zero.py planted --method da --family arcq --x0 19.6+0j --wp 1.187 --csv third_zero_planted.csv \
        --label da_arcq_in
The fourth zero's rows (step 6; how many coefficients a test of it needs):
    python3 third_zero.py planted --family arc --zero 4 --wp 1.27 --nodes 1.26,1.27,1.28 --x0 24.1+0.1j \
        --ncoef 23,29 --seeds 1,2,3 --csv third_zero_planted.csv --label arc_fourth     (and --ncoef 35,41)
"""
import argparse
import csv
import glob
import hashlib
import itertools
import json
import multiprocessing as mproc
import os
import statistics
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lapl  # noqa: E402
import second_zero  # noqa: E402

NSER = 220


def low_priority():
    """below-normal priority (Windows) or nice 10"""
    try:
        if os.name == "nt":
            import ctypes
            k = ctypes.windll.kernel32
            k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint]
            k.GetCurrentProcess.restype = ctypes.c_void_p
            k.SetPriorityClass(k.GetCurrentProcess(), 0x4000)
        else:
            os.nice(10)
    except (OSError, AttributeError):
        pass


# ---------------------------------------------------------------------------------------------------- data

def node_files(dirs, w):
    out = []
    for d in dirs:
        for pat in (f"sigF_w{w}_*.json", f"sigF_w{w}_*.partial.json"):
            out += glob.glob(os.path.join(d, pat))
    return sorted(set(out))


def read_sigma_str(path):
    for attempt in range(5):          # a partial file may be mid-write
        try:
            with open(path) as f:
                return json.load(f)["sigma_str"]
        except (json.JSONDecodeError, KeyError):
            time.sleep(2)
    raise SystemExit(f"cannot read {path}")


def load_nodes(dirs, nodes):
    """the longest sigma file per node -> ({w: [(re, im) decimal strings]}, {w: file})"""
    sig, src = {}, {}
    for w in nodes:
        best = None
        for p in node_files(dirs, w):
            s = read_sigma_str(p)
            if best is None or len(s) > len(best[0]):
                best = (s, p)
        if best is None:
            raise SystemExit(f"no sigF_w{w}_*.json in {dirs}")
        sig[w], src[w] = best
    return sig, src


def as_mpc(strs):
    return [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in strs]


def to_str(sig):
    """mpc list -> decimal string pairs that give the same numbers back at lapl.DPS"""
    with mp.workdps(lapl.DPS + 5):
        return [[mp.nstr(s.real, lapl.DPS + 3, strip_zeros=True), mp.nstr(s.imag, lapl.DPS + 3, strip_zeros=True)]
                for s in sig]


# ---------------------------------------------------------------------------------------------------- approximants

def degree_window(tot):
    if 19 <= tot <= 22:
        return 5, 9
    m = round(tot / 3)
    return max(1, m - 2), m + 2


def members_for(nd):
    """every approximant that uses exactly nd coefficients"""
    tot = nd - 2
    lo, hi = degree_window(tot)
    out = [("qhp", list(t)) for t in lapl.qhp_triples(tot, lo, hi)]
    tot = nd - 1
    lo = 8 if tot >= 20 else max(4, tot // 2 - 3)
    out += [("pade", list(t)) for t in lapl.pade_pairs(tot, lo)]
    return out


def da_members(nd):
    """differential approximants that use exactly nd coefficients, degrees balanced.  da2: [d0, d1, d2] of P0, P1,
    P2; da1: [d0, d1, K] of P0, P1 and R"""
    out = []
    for d1 in range(2, nd):
        for d0 in range(max(1, d1 - 2), d1 + 2):
            K = nd - d1 - d0 - 2
            if -1 <= K <= d1 + 2 and abs(d1 - (nd - 2) / 3) <= 2:
                out.append(("da1", [d0, d1, K]))
    for d2 in range(2, nd):
        for d1 in range(max(1, d2 - 2), d2 + 1):
            d0 = nd - d2 - d1 - 2
            if max(1, d2 - 3) <= d0 <= d2 + 1:
                out.append(("da2", [d0, d1, d2]))
    return out


def da_extend(c, kind, deg, N):
    """c~_0..c~_N from sum_k P_k(t) theta^k F = R(t), theta = t d/dt, P_m(0) = 1, which reproduces the nd = len(c)
    coefficients of the data (inhomogeneous or second-order differential approximant; Guttmann, in Phase Transitions
    and Critical Phenomena 13, 1989)"""
    nd = len(c)
    degs, K = (deg[:2], deg[2]) if kind == "da1" else (deg, -1)
    m = len(degs) - 1
    cols = [(k, j) for k in range(m + 1) for j in range(degs[k] + 1) if not (k == m and j == 0)]
    cols += [("R", j) for j in range(K + 1)]
    assert len(cols) == nd, (kind, deg, nd)
    A, b = mp.matrix(nd, nd), mp.matrix(nd, 1)
    for n in range(nd):
        for i, (k, j) in enumerate(cols):
            if k == "R":
                A[n, i] = -1 if j == n else 0
            else:
                A[n, i] = mp.mpf(n - j) ** k * c[n - j] if j <= n else 0
        b[n] = -mp.mpf(n) ** m * c[n]
    sol = mp.lu_solve(A, b)
    P = [[mp.mpc(0)] * (d + 1) for d in degs]
    P[m][0] = mp.mpc(1)
    R = [mp.mpc(0)] * (K + 1)
    for v, (k, j) in zip(sol, cols):
        if k == "R":
            R[j] = v
        else:
            P[k][j] = v
    f = list(c)
    for n in range(nd, N + 1):
        t = -R[n] if n <= K else mp.mpc(0)
        for k in range(m + 1):
            for j in range(1, min(degs[k], n) + 1):
                t += P[k][j] * mp.mpf(n - j) ** k * f[n - j]
        f.append(-t / mp.fsum(P[k][0] * mp.mpf(n) ** k for k in range(m + 1)))
    return f, {}


def one_member(task):
    """one approximant at one node: everything that does not depend on the Domb-Sykes radius"""
    strs, kind, deg, x0 = task
    mp.mp.dps = lapl.DPS
    c = lapl.laplace_coeffs(as_mpc(strs))
    nd = len(c)
    x0c = mp.mpc(x0.real, x0.imag)
    X = abs(x0c)
    try:
        if kind == "qhp":
            ct, info = lapl.qhp_extend(c, *deg, NSER)
        elif kind == "pade":
            ct, info = lapl.pade_extend(c, *deg, NSER)
        else:
            ct, info = da_extend(c, kind, deg, NSER)
    except Exception as e:  # noqa: BLE001
        return {"why": [f"error {e}"], "growth": None}
    # A2 is applied when the sets are pooled, so the radius here is infinite
    ok, why = lapl.admissible(c, ct, mp.inf, X, info, nd)
    g = lapl.growth(ct, NSER)
    rec = {"why": why, "growth": mp.nstr(g, 30)}
    if ok:
        x1, zi = lapl.find_zero(ct, x0c)
        rec.update({"x1": [float(x1.real), float(x1.imag)], "newton": zi["converged"],
                    "last_rel": float(zi["last_rel"])})
        if not zi["converged"] or abs(x1 - x0c) > 1.5:
            rec["why"] = why + ["Z newton or far zero"]
    return rec


def task_key(task):
    strs, kind, deg, x0 = task
    text = json.dumps([strs, kind, deg, [x0.real, x0.imag], lapl.DPS, NSER])
    return hashlib.sha256(text.encode()).hexdigest()[:32]


class Runner:
    def __init__(self, procs=4, cache=None, log=print):
        self.procs, self.cache, self.log = procs, cache, log
        self.pool = None
        self.mem = {}
        if cache:
            os.makedirs(cache, exist_ok=True)

    def run(self, tasks):
        keys = [task_key(t) for t in tasks]
        todo = {}
        for k, t in zip(keys, tasks):
            if k in self.mem:
                continue
            p = self.cache and os.path.join(self.cache, k + ".json")
            if p and os.path.exists(p):
                self.mem[k] = json.load(open(p))
            else:
                todo[k] = t
        if todo:
            t0 = time.time()
            if self.procs > 1:
                if self.pool is None:
                    self.pool = mproc.get_context("spawn").Pool(self.procs, initializer=low_priority)
                res = self.pool.imap(one_member, list(todo.values()), chunksize=1)
            else:
                res = map(one_member, todo.values())
            for n, (k, r) in enumerate(zip(todo, res), 1):
                self.mem[k] = r
                if self.cache:
                    tmp = os.path.join(self.cache, k + ".tmp")
                    with open(tmp, "w") as f:
                        json.dump(r, f)
                    os.replace(tmp, os.path.join(self.cache, k + ".json"))
                if n % 100 == 0:
                    self.log(f"    {n}/{len(todo)} approximants [{time.time() - t0:.0f}s]")
        return [self.mem[k] for k in keys]

    def close(self):
        if self.pool:
            self.pool.close()
            self.pool.join()
            self.pool = None


def node_records(runner, sigstrs, x0, ncoef, method="lapl"):
    """{w: [record]} for the approximants of ncoef-2..ncoef coefficients, A2 applied with the radius of ncoef.  A2 is
    not applied to differential approximants: the roots of their leading polynomial that are only apparent carry no
    weight but set the growth rate at n = 220; a root with weight fails A3"""
    tasks, meta = [], []
    for w, strs in sigstrs.items():
        for nd in (ncoef, ncoef - 1, ncoef - 2):
            for kind, deg in (members_for if method == "lapl" else da_members)(nd):
                tasks.append((strs[:nd], kind, deg, x0))
                meta.append((w, kind, deg, nd))
    res = runner.run(tasks)
    mp.mp.dps = lapl.DPS
    zeta = {}
    for w, strs in sigstrs.items():
        c = lapl.laplace_coeffs(as_mpc(strs[:ncoef]))
        zeta[w] = lapl.domb_sykes(c, len(c) - 3)[0]
    out = {w: [] for w in sigstrs}
    for (w, kind, deg, nd), r in zip(meta, res):
        why = list(r["why"])
        if method == "lapl" and r["growth"] is not None and not mp.mpf(r["growth"]) <= mp.mpf("1.25") * abs(zeta[w]):
            why.append(f"A2 growth {float(r['growth']):.4g}")
        rec = {"kind": kind, "deg": deg, "nd": nd, "why": why, "ok": not why and "x1" in r}
        if "x1" in r:
            rec["x1"] = r["x1"]
        out[w].append(rec)
    return out, {w: [float(z.real), float(z.imag)] for w, z in zeta.items()}


def set_list(ncoef, method="lapl"):
    pooled = (ncoef - 2, ncoef - 1, ncoef)
    if method == "da":
        s = [("primary", "da2", pooled)] + [(f"da2_{n}", "da2", (n,)) for n in (ncoef, ncoef - 1, ncoef - 2)]
        return s + [("da1", "da1", pooled)]
    s = [("primary", "qhp", (ncoef - 2, ncoef - 1, ncoef))]
    s += [(f"qhp{n}", "qhp", (n,)) for n in (ncoef, ncoef - 1, ncoef - 2)]
    s += [("pade", "pade", (ncoef - 2, ncoef - 1, ncoef))]
    s += [(f"pade{n}", "pade", (n,)) for n in (ncoef, ncoef - 1, ncoef - 2)]
    return s


# ---------------------------------------------------------------------------------------------------- pooling

def quad_eval(ws, ys, w):
    """the polynomial through (ws, ys) (degree len - 1 <= 2), centred on the middle node as second_zero.quad_root"""
    import numpy as np
    wc = ws[len(ws) // 2]
    co = np.polyfit(np.array(ws, float) - wc, np.array(ys, float), len(ws) - 1)
    return float(np.polyval(co, w - wc))


def quad_root(ws, ys, lo, hi):
    """roots in [lo, hi] of the quadratic through three points (second_zero.quad_root with its centre at the middle
    node, so that nodes 1.09,1.10,1.11 give the same bits)"""
    import numpy as np
    wc = ws[len(ws) // 2]
    co = np.polyfit(np.array(ws, float) - wc, np.array(ys, float), 2)
    rts = [r.real + wc for r in np.roots(co) if abs(r.imag) < 1e-12]
    return sorted(float(r) for r in rts if lo - 1e-12 <= r <= hi + 1e-12)


def summarize(recs, kind, nds, nodes, bracket):
    wsf = [float(w) for w in nodes]
    node = {}
    for w in nodes:
        xs = [r["x1"] for r in recs[w] if r["ok"] and r["kind"] == kind and r["nd"] in nds]
        tot = sum(1 for r in recs[w] if r["kind"] == kind and r["nd"] in nds)
        if not xs:
            node[w] = {"n": 0, "of": tot}
            continue
        re = [x[0] for x in xs]
        im = [x[1] for x in xs]
        node[w] = {"n": len(xs), "of": tot, "re": statistics.median(re), "im": statistics.median(im),
                   "re_half_range": (max(re) - min(re)) / 2, "im_half_range": (max(im) - min(im)) / 2}
    out = {"n": min(node[w]["n"] for w in nodes), "node": node}
    if not out["n"] or len(nodes) != 3:
        return out
    med_im = [node[w]["im"] for w in nodes]
    hr = [node[w]["im_half_range"] for w in nodes]
    out["median_im_sign_change"] = (min(med_im) < 0 < max(med_im))
    rts = quad_root(wsf, med_im, *bracket)
    env = []
    for s in itertools.product([-1, 1], repeat=3):
        r = quad_root(wsf, [m + si * h for m, si, h in zip(med_im, s, hr)], *bracket)
        env.append(r[0] if r else None)
    found = [e for e in env if e is not None]
    out["cross_envelope"] = [min(found), max(found)] if found else None
    out["envelope_all_cross"] = len(found) == len(env)
    if rts:
        w = out["cross"] = rts[0]
        out["dw"] = max(abs(e - w) for e in found) if found and out["envelope_all_cross"] else None
        x = out["x_re"] = quad_eval(wsf, [node[v]["re"] for v in nodes], w)
        out["dx"] = max(node[v]["re_half_range"] for v in nodes)
        out["A"] = x ** 0.5 if x > 0 else None
    by = [{(tuple(r["deg"]), r["nd"]): r for r in recs[w] if r["ok"] and r["kind"] == kind and r["nd"] in nds}
          for w in nodes]
    keys = set(by[0]) & set(by[1]) & set(by[2])
    cr = []
    for k in sorted(keys):
        r = quad_root(wsf, [b[k]["x1"][1] for b in by], *bracket)
        if r:
            cr.append((r[0], quad_eval(wsf, [b[k]["x1"][0] for b in by], r[0])))
    out["n_members"], out["n_members_cross"] = len(keys), len(cr)
    if cr:
        out["members_cross_range"] = [min(c[0] for c in cr), max(c[0] for c in cr)]
        out["members_x_range"] = [min(c[1] for c in cr), max(c[1] for c in cr)]
    return out


def estimate(runner, sigstrs, x0, ncoef, nodes, bracket, method="lapl"):
    recs, zeta = node_records(runner, sigstrs, x0, ncoef, method)
    res = {"ncoef": ncoef, "nodes": nodes, "x0": [x0.real, x0.imag], "bracket": bracket, "zeta_ds": zeta,
           "records": recs, "sets": {}}
    for name, kind, nds in set_list(ncoef, method):
        res["sets"][name] = summarize(recs, kind, nds, nodes, bracket)
    return res


def fmt(res, log=print, names=None):
    nodes = res["nodes"]
    log(f"  ncoef {res['ncoef']}, x0 {complex(*res['x0'])}, bracket {res['bracket']}")
    for name, s in res["sets"].items():
        if names and name not in names:
            continue
        if not s["n"]:
            log(f"  {name}: no approximant admitted at " +
                ", ".join(f"{w} (0/{s['node'][w]['of']})" for w in nodes if not s["node"][w]["n"]))
        line = "  ".join(
            f"{w} ({s['node'][w]['n']}/{s['node'][w]['of']}): " +
            (f"{s['node'][w]['re']:.5f} {s['node'][w]['im']:+.5f}i (+-{s['node'][w]['re_half_range']:.1e}, "
             f"+-{s['node'][w]['im_half_range']:.1e}i)" if s["node"][w]["n"] else "-") for w in nodes)
        log(f"  {name}: {line}")
        if s["n"] and len(nodes) == 3:
            env = s["cross_envelope"]
            text = (f"crossing w* {s['cross']:.5f}, x* {s['x_re']:.4f}, A {s['A']:.5f}, dx {s['dx']:.1e}"
                    if "cross" in s else "no crossing of the medians in the bracket")
            text += (f", envelope {env[0]:.5f}-{env[1]:.5f}{'' if s['envelope_all_cross'] else ' (some shifts: none)'}"
                     if env else ", envelope: no crossing")
            if s.get("dw") is not None:
                text += f", dw {s['dw']:.1e}"
            text += f"; members at all nodes {s['n_members']}, {s['n_members_cross']} cross"
            if s["n_members_cross"]:
                text += f" in {s['members_cross_range'][0]:.5f}-{s['members_cross_range'][1]:.5f}"
            log(f"     {text}")


CSV_HEAD = ("label,ncoef,set,w_node,n_admitted,n_of,re_x1,im_x1,re_half_range,im_half_range,"
            "w_cross,w_env_lo,w_env_hi,dw,x_cross,dx,A_cross")


def csv_rows(label, res):
    rows = []
    for name, s in res["sets"].items():
        for w in res["nodes"]:
            nd = s["node"][w]
            vals = [label, res["ncoef"], name, w, nd["n"], nd["of"]]
            vals += [f"{nd[k]:.9g}" if nd["n"] else "" for k in ("re", "im", "re_half_range", "im_half_range")]
            env = s.get("cross_envelope")
            vals += [f"{s['cross']:.7f}" if "cross" in s else "",
                     f"{env[0]:.7f}" if env else "", f"{env[1]:.7f}" if env else "",
                     f"{s['dw']:.3g}" if s.get("dw") is not None else "",
                     f"{s['x_re']:.6f}" if "cross" in s else "", f"{s['dx']:.3g}" if "cross" in s else "",
                     f"{s['A']:.6f}" if s.get("A") else ""]
            rows.append(",".join(str(v) for v in vals))
    return rows


# ---------------------------------------------------------------------------------------------------- planted families

NOISE_SEED_STEP = 1000      # node j of seed s uses numpy seed s + 1000 j, as second_zero.py


class Planted:
    """planted.py's Kummer family (with da = 0) or arc_family.py's arc family, its parameters from a fit on the
    virtual nodes 1.09, 1.10, 1.11 (real w = virtual w + offset), shifted in w so that its third zero (or, arc only,
    its fourth) is real at wp."""

    def __init__(self, family, wp, fit=None, offset=0.0, zero=3):
        mp.mp.dps = 50
        self.family = family
        self.offset = mp.mpf(str(offset))
        if family == "kummer":
            import planted
            b = planted.Family.__new__(planted.Family)
            b.fit, b.eps, b.da = fit or planted.load_fit(), planted.EPS, mp.mpc(0)
        elif family == "arc":
            import arc_family
            b = arc_family.ArcBase(fit)
        elif family == "arcq":
            b = composed_arc(fit)
        else:
            raise SystemExit(f"unknown family {family}")
        self.base = b
        # the zero near its own crossing, to start from: third near real w = 1.2, fourth near 1.27
        x_start, lo, hi = {3: ("18.7+0.2j", "1.177", "1.197"), 4: ("24.15+0.01j", "1.265", "1.275")}[zero]
        if family == "arcq":
            x_start, lo, hi = "19.4+0.37j", "1.19", "1.21"     # its third zero sits higher
        if zero == 4 and family != "arc":
            raise SystemExit("the Kummer family's fourth zero never reaches the real axis")
        self.x_nat = mp.mpc(complex(x_start))
        self.wp = mp.mpf(str(wp))
        # the family's own crossing, searched from the same place whatever wp is
        self.wnat = self._w_nat(mp.mpf(lo) - self.offset, mp.mpf(hi) - self.offset)
        self.shift = self.wp - self.offset - self.wnat
        with mp.workdps(40):
            self.x_true = +self._x1(self.wnat)

    def _x1(self, v, x0=None):
        """the base family's zero at virtual w = v, by Newton from x0"""
        x0 = self.x_nat if x0 is None else x0
        if self.family in ("arc", "arcq"):
            return self.base.x1(v, x0)
        # Newton, stopped by the step: mpmath's secant jumps away when it starts on a root already converged
        with mp.workdps(50):
            x = mp.mpc(x0)
            for _ in range(60):
                dx = self.base.S(x, v) / mp.diff(lambda y: self.base.S(y, v), x)
                x -= dx
                if abs(dx) < mp.mpf("1e-35") * abs(x):
                    return x
            raise RuntimeError(f"no zero from {mp.nstr(x0, 8)} at virtual w {mp.nstr(v, 8)}")

    def _w_nat(self, lo, hi):
        """the virtual w at which Im x1 = 0: steps of 0.01 until the sign changes (Im x1 falls as w rises), then the
        secant inside that step; a secant from lo and hi alone can leave the range where Newton follows the zero"""
        with mp.workdps(40):
            v = lo
            x = self._x1(v, self.x_nat)
            step = mp.mpf("0.01") if x.imag > 0 else mp.mpf("-0.01")
            older = x
            for _ in range(40):
                new = self._x1(v + step, 2 * x - older)
                if new.imag * x.imag <= 0:
                    break
                v, x, older = v + step, new, x
            else:
                raise RuntimeError(f"no crossing within 40 steps of virtual w {mp.nstr(lo, 8)}")
            last = [x]

            def f(u):
                last[0] = self._x1(u, last[0])
                return last[0].imag
            w = mp.findroot(f, (v, v + step), solver="secant", tol=mp.mpf("1e-25"), maxsteps=60)
            self.x_nat = last[0]
            return w

    def x1(self, w):
        return self._x1(mp.mpf(str(w)) - self.offset - self.shift)

    def sigma(self, w, ncoef):
        return self.base.sigma(mp.mpf(str(w)) - self.offset - self.shift, ncoef - 1)


def composed_arc(fit, eps="0.05"):
    """arc_family's arc with F replaced by (1 - eps) F / (1 - eps F): the reciprocal makes F not D-finite (no linear
    ODE with polynomial coefficients), with infinitely many singularities off the first sheet, so differential
    approximants cannot be exact on it, as they can on the two other families"""
    import arc_family

    class Composed(arc_family.ArcBase):
        def coeffs(self, w, nmax=arc_family.NSER):
            key = ("q", mp.nstr(mp.mpf(w), 40), nmax)
            if key not in self._cache:
                c = arc_family.ArcBase.coeffs(self, w, nmax)
                with mp.workdps(arc_family.SDPS):
                    e = mp.mpf(eps)
                    d = []
                    for n in range(nmax + 1):
                        t = c[n] * (1 - e) + e * mp.fsum(c[k] * d[n - k] for k in range(1, n + 1))
                        d.append(t / (1 - e * c[0]))
                self._cache[key] = d
            return self._cache[key]

    return Composed(fit)


def planted_sigs(fam, nodes, ncoef, seed, noise):
    import planted
    mp.mp.dps = 50
    exact = [fam.sigma(w, ncoef) for w in nodes]
    out = {}
    with mp.workdps(50):
        for j, (w, s) in enumerate(zip(nodes, exact)):
            out[w] = to_str(planted.noisy(s, seed + NOISE_SEED_STEP * j, noise))
    return out


def fit_family(path):
    if not path:
        return None, 0.0
    d = json.load(open(path))
    return d["fit"], d["offset"]


def judge(res_set, wp, x_true, outside):
    """the pass criteria of forecast.md for one seed"""
    A_true = float(x_true.real) ** 0.5
    nd = res_set
    if not nd["n"]:
        return False, {"why": "no approximant admitted at a node"}
    if outside:
        ok = not nd["median_im_sign_change"]
        return ok, {"sign_change": nd["median_im_sign_change"]}
    if "cross" not in nd:
        return False, {"why": "no crossing"}
    ew, eA = nd["cross"] - wp, (nd["A"] or 0.0) - A_true
    env = nd["cross_envelope"]
    return abs(ew) <= W_BAR and abs(eA) <= A_BAR, {
        "w_err": ew, "A_err": eA, "dw": nd.get("dw"), "dx": nd["dx"],
        "covered": bool(env and nd["envelope_all_cross"] and env[0] <= wp <= env[1])}


W_BAR, A_BAR = 0.002, 0.003          # forecast.md, step 3


def cmd_planted(a, runner, log):
    nodes = a.nodes.split(",")
    fit, offset = fit_family(a.fit)
    wp = float(a.wp)
    noise, dw_mut = a.noise, 0.0
    if a.mutate:
        kind, val = a.mutate.split(":")
        if kind == "wshift":
            dw_mut = float(val)
        elif kind == "noise":
            noise = float(val)
        else:
            raise SystemExit(f"unknown mutation {a.mutate}")
        log(f"MUTATED: {a.mutate}")
    outside = wp > float(nodes[-1]) or wp < float(nodes[0])
    x0 = complex_arg(a.x0)
    fam = Planted(a.family, wp + dw_mut, fit, offset, a.zero)
    x_p = fam.x1(wp + dw_mut)
    truth = {w: complex(fam.x1(w)) for w in nodes}
    log(f"family {a.family}, w_p {wp}{' (planted at ' + str(wp + dw_mut) + ')' if dw_mut else ''}, "
        f"{'outside' if outside else 'inside'} the nodes; w_nat {mp.nstr(fam.wnat + fam.offset, 8)}, shift "
        f"{mp.nstr(fam.shift, 6)}; x1(w_p) {mp.nstr(x_p, 10)}, A {float(x_p.real) ** 0.5:.6f}; noise {noise:g}")
    for w in nodes:
        log(f"  true x1({w}) = {truth[w].real:.6f} {truth[w].imag:+.6f}i")
    bracket = [float(v) for v in a.bracket.split(",")] if a.bracket else [float(nodes[0]), float(nodes[-1])]
    seeds = [int(v) for v in a.seeds.split(",")]
    summary, rows = {}, []
    for ncoef in [int(v) for v in a.ncoef.split(",")]:
        npass, stats = 0, []
        for seed in seeds:
            sigs = planted_sigs(fam, nodes, ncoef, seed, noise)
            res = estimate(runner, sigs, x0, ncoef, nodes, bracket, a.method)
            p = res["sets"]["primary"]
            ok, info = judge(p, wp, x_p, outside)
            npass += ok
            xerr = [abs(complex(p["node"][w]["re"], p["node"][w]["im"]) - truth[w]) for w in nodes if p["node"][w]["n"]]
            info["x1_err_max"] = max(xerr) if xerr else None
            stats.append(info)
            log(f"  ncoef {ncoef} seed {seed}: " +
                (f"w* {p['cross']:.5f} (err {info['w_err']:+.1e}), A err {info['A_err']:+.1e}, dw "
                 f"{'-' if info['dw'] is None else format(info['dw'], '.1e')}, dx {info['dx']:.1e}, covered "
                 f"{info['covered']}" if "w_err" in info else str(info)) +
                (f", max x1 err {info['x1_err_max']:.1e}" if xerr else "") + f": {'pass' if ok else 'FAIL'}")
        summary[ncoef] = {"passed": npass, "of": len(seeds), "seeds": stats}
        num = [s for s in stats if "w_err" in s]
        line = f"  ncoef {ncoef}: {npass}/{len(seeds)} pass"
        if num:
            dws = [s["dw"] for s in num if s["dw"] is not None]
            line += (f"; max |w err| {max(abs(s['w_err']) for s in num):.1e}, max |A err| "
                     f"{max(abs(s['A_err']) for s in num):.1e}, median dw "
                     f"{statistics.median(dws) if dws else float('nan'):.1e}, covered "
                     f"{sum(s['covered'] for s in num)}/{len(num)}")
        log(line)
        rows.append([a.label or a.family, a.family, wp, a.x0, ncoef, noise, a.mutate or "", npass, len(seeds),
                     f"{max((abs(s['w_err']) for s in num), default=float('nan')):.3g}",
                     f"{max((abs(s['A_err']) for s in num), default=float('nan')):.3g}",
                     f"{statistics.median([s['dw'] for s in num if s['dw'] is not None]) if any(s['dw'] is not None for s in num) else float('nan'):.3g}",
                     f"{max((s['x1_err_max'] for s in stats if s.get('x1_err_max') is not None), default=float('nan')):.3g}",
                     len([s for s in num if s["covered"]])])
    ok_all = all(v["passed"] == v["of"] for v in summary.values())
    log(f"planted {a.family} w_p {wp}{' ' + a.mutate if a.mutate else ''}: " +
        ", ".join(f"n {k} {v['passed']}/{v['of']}" for k, v in summary.items()) + f": {'PASS' if ok_all else 'FAIL'}")
    if a.out:
        with open(a.out, "w") as f:
            json.dump({"family": a.family, "wp": wp, "nodes": nodes, "noise": noise, "mutate": a.mutate,
                       "x_true": [float(x_p.real), float(x_p.imag)], "summary": summary}, f, indent=1)
    if a.csv:
        new = not os.path.exists(a.csv)
        with open(a.csv, "a", newline="\n") as f:
            if new:
                f.write("label,family,w_p,x0,ncoef,noise,mutate,passed,of,max_w_err,max_A_err,median_dw,max_x1_err,covered\n")
            f.write("\n".join(",".join(str(v) for v in r) for r in rows) + "\n")
    return 0 if ok_all else 1


# ---------------------------------------------------------------------------------------------------- family fits

VNODES = ["1.09", "1.10", "1.11"]       # the fitted families' own node labels; real w = label + offset


def fit_arc_on(sig, ncoef):
    """fit_arc.py's joint fit (#214) on the three sigma lists sig[virtual node], with ncoef coefficients"""
    import math

    import numpy as np

    import fit_arc
    with mp.workdps(40):
        c = {w: np.array([complex(sig[w][n] * math.factorial(n)) for n in range(ncoef)]) for w in VNODES}
    fit_arc.N = ncoef
    fit_arc.load_c = lambda D, w: c[w]
    return fit_arc.fit(None)


def fit_kummer_on(sig, ncoef):
    """fit_kummer.py's per-node fit (#203) with ncoef coefficients, started also from the fit at 1.10"""
    import numpy as np
    from scipy.optimize import least_squares

    import fit_kummer
    import planted
    mp.mp.dps = 30
    f10 = planted.load_fit()
    za, zp, a, b = (complex(*f10["1.10"][k]) for k in ("za", "zp", "a", "b")) if "1.10" in f10 else \
        (complex(*f10["1.09"][k]) for k in ("za", "zp", "a", "b"))
    dz = zp - za
    starts = [[za.real, za.imag, dz.real, dz.imag, a.real, a.imag, b.real, b.imag],
              [0.68, 0, 1.0, 1.2, 1, 0, 8, -3], [0.8, 0.1, 0.8, 1.1, 1.5, -0.5, 8, -2]]
    out = {}
    for w in VNODES:
        s = sig[w]

        def res(p):
            m = fit_kummer.model_sigma(*fit_kummer.unpack(p), N=ncoef)
            r = []
            for n in range(1, ncoef):
                v = mp.log(m[n] / s[n])
                r += [float(v.real), float(v.imag)]
            return np.array(r)
        best = None
        for st in starts:
            q = least_squares(res, st, method="lm", xtol=1e-14, ftol=1e-14, max_nfev=4000)
            if best is None or q.cost < best.cost:
                best = q
        za, dz, a, b = fit_kummer.unpack(best.x)
        rr = res(best.x)
        out[w] = {"za": [float(za.real), float(za.imag)], "zp": [float((za + dz).real), float((za + dz).imag)],
                  "a": [float(a.real), float(a.imag)], "b": [float(b.real), float(b.imag)],
                  "abs_log_ratio": [float(np.hypot(rr[2 * i], rr[2 * i + 1])) for i in range(ncoef - 1)],
                  "cost": float(best.cost)}
        starts = [list(best.x)] + starts[1:]
    return out


def cmd_fit(a, runner, log):
    nodes = a.nodes.split(",")
    sig, src = load_nodes(a.data.split(","), nodes)
    n = int(a.ncoef) if a.ncoef else min(len(s) for s in sig.values())
    offset = round(float(nodes[1]) - 1.10, 6)
    mp.mp.dps = lapl.DPS
    virt = {v: as_mpc(sig[w][:n]) for v, w in zip(VNODES, nodes)}
    if a.family == "arc":
        fit = fit_arc_on(virt, n)
        worst = fit["max_abs_log_ratio_n1_22"]
    else:
        fit = fit_kummer_on(virt, n)
        worst = {w: max(fit[w]["abs_log_ratio"]) for w in VNODES}
    for v, w in zip(VNODES, nodes):
        log(f"  {a.family} fit at {w} ({n} coefficients): max |log(sigma_family/sigma_data)| {worst[v]:.2e}")
    with open(a.out, "w") as f:
        json.dump({"family": a.family, "nodes": nodes, "ncoef": n, "offset": offset, "sources": src, "fit": fit}, f,
                  indent=1)
    return 0


# ---------------------------------------------------------------------------------------------------- commands

def complex_arg(t):
    return complex(t.replace("i", "j"))


def cmd_zero(a, runner, log):
    nodes = a.nodes.split(",")
    sig, src = load_nodes(a.data.split(","), nodes)
    common = min(len(s) for s in sig.values())
    for w in nodes:
        log(f"  node {w}: {len(sig[w])} coefficients, {src[w]}")
    bracket = [float(v) for v in a.bracket.split(",")] if a.bracket else [float(nodes[0]), float(nodes[-1])]
    want = [int(v) for v in a.ncoef.split(",")] if a.ncoef else [common]
    out, rows = {}, []
    for n in want:
        if n > common:
            log(f"  ncoef {n}: only {common} common coefficients, skipped")
            continue
        t0 = time.time()
        res = estimate(runner, {w: sig[w][:n] for w in nodes}, complex_arg(a.x0), n, nodes, bracket, a.method)
        fmt(res, log)
        log(f"  [{time.time() - t0:.0f}s]")
        out[str(n)] = res
        rows += csv_rows(a.label, res)
    if a.out:
        with open(a.out, "w") as f:
            json.dump({"sources": src, "results": out}, f, indent=1)
    if a.csv:
        new = not os.path.exists(a.csv)
        with open(a.csv, "a", newline="\n") as f:
            if new:
                f.write(CSV_HEAD + "\n")
            f.write("\n".join(rows) + "\n")
    return 0


def cmd_reproduce(a, runner, log):
    """second_zero.py's real run again through this file's path, compared number for number"""
    nodes = second_zero.WS
    sig, src = load_nodes(a.data.split(","), nodes)
    sig = {w: s[:23] for w, s in sig.items()}
    if a.mutate:
        kind, val = a.mutate.split(":")
        if kind != "noise":
            raise SystemExit(f"unknown mutation {a.mutate}")
        import planted
        with mp.workdps(lapl.DPS):
            sig = {w: to_str(planted.noisy(as_mpc(s), 1 + j, float(val))) for j, (w, s) in enumerate(sig.items())}
        log(f"  MUTATED: relative noise {val} on every sigma")
    res = estimate(runner, sig, complex(13.5), 23, list(nodes), [1.09, 1.11])
    fmt(res, log)
    ref = json.load(open(a.ref))
    bad, worst, ncmp = [], 0.0, 0

    def cmp(tag, x, y):
        nonlocal worst, ncmp
        ncmp += 1
        d = abs(x - y)
        worst = max(worst, d)
        if d > a.tol:
            bad.append(f"{tag}: {x!r} vs {y!r}")

    for name, _, _ in second_zero.SETS:
        s, r = res["sets"][name], ref[name]
        for w in nodes:
            for k in ("re", "im", "re_half_range", "im_half_range"):
                cmp(f"{name} {w} {k}", s["node"][w][k], r["node"][w][k])
            cmp(f"{name} {w} n", s["node"][w]["n"], r["node"][w]["n"])
        cmp(f"{name} cross", s.get("cross", 0.0), r.get("cross", 0.0))
        for i in range(2):
            cmp(f"{name} envelope {i}", s["cross_envelope"][i], r["cross_envelope"][i])
    for line in bad[:6]:
        log(f"  differs: {line}")
    log(f"reproduce: {ncmp} numbers against {a.ref}, largest difference {worst:.1e}, tolerance {a.tol:g}: "
        f"{'PASS' if not bad else f'FAIL ({len(bad)} differ)'}")
    return 1 if bad else 0


def spread_forecast(res17_23):
    """log-linear fit of the half-ranges against the number of coefficients, and dIm x1/dw from the medians"""
    import numpy as np
    out = []
    ns = sorted(int(n) for n in res17_23)
    for name, part in [("primary", "im_half_range"), ("primary", "re_half_range"), ("qhp", "im_half_range"),
                       ("qhp", "re_half_range")]:
        for w in ["1.09", "1.10", "1.11"]:
            pts = []
            for n in ns:
                key = name if name == "primary" else f"qhp{n}"
                nd = res17_23[str(n)]["sets"][key]["node"][w]
                if nd["n"] > 1 and nd[part] > 0:
                    pts.append((n, nd[part]))
            co = np.polyfit([p[0] for p in pts], np.log([p[1] for p in pts]), 1)
            out.append({"set": name, "part": part, "w": w, "n_used": [p[0] for p in pts],
                        "values": [p[1] for p in pts], "per_coefficient_factor": float(np.exp(co[0])),
                        "at23": float(np.exp(np.polyval(co, 23))), "at27": float(np.exp(np.polyval(co, 27)))})
    res = res17_23[str(ns[-1])]["sets"]["primary"]["node"]
    slope = (res["1.11"]["im"] - res["1.09"]["im"]) / 0.02
    return out, slope


def cmd_spread(a, runner, log):
    d = json.load(open(a.json))["results"]
    rows, slope = spread_forecast(d)
    log(f"dIm x1/dw from the medians at 1.09 and 1.11 with {max(int(n) for n in d)} coefficients: {slope:.2f}")
    for r in rows:
        vals = " ".join(f"{n}:{v:.2f}" for n, v in zip(r["n_used"], r["values"]))
        log(f"{r['set']:7s} {r['part']:13s} w {r['w']}: {vals}; factor per coefficient "
            f"{r['per_coefficient_factor']:.3f}; at 23: {r['at23']:.3f}, at 27: {r['at27']:.3f}")
    for name in ("primary", "qhp"):
        for n in ("at23", "at27"):
            im = statistics.median([r[n] for r in rows if r["set"] == name and r["part"] == "im_half_range"])
            re = statistics.median([r[n] for r in rows if r["set"] == name and r["part"] == "re_half_range"])
            log(f"forecast {name} {n}: Im half-range {im:.3f}, Re half-range {re:.3f}, w spread {im / abs(slope):.4f}")
    return 0


def cmd_verdict(a, runner, log):
    """SAME ZERO when w and A = sqrt(Re x) both agree with the solves' within the larger of the two errors.  Exit 0 same,
    1 other, 2 when the spread decides nothing."""
    with open(a.csv) as f:
        rows = [r for r in csv.DictReader(f)
                if r["label"] == a.label and r["set"] == "primary" and int(r["ncoef"]) == a.ncoef]
    w_s = a.w + (float(a.mutate.removeprefix("wshift:")) if a.mutate else 0.0)
    if a.mutate:
        log(f"MUTATED: {a.mutate}")
    if not rows or not rows[0]["dw"] or float(rows[0]["dw"]) > 0.01:
        log(f"{a.label}, {a.ncoef} coefficients: dw {rows[0]['dw'] or 'not defined' if rows else 'no row'}: DECIDES NOTHING")
        return 2
    w, dw, x, dx = (float(rows[0][k]) for k in ("w_cross", "dw", "x_cross", "dx"))
    A, dA = x ** 0.5, ((x + dx) ** 0.5 - (x - dx) ** 0.5) / 2
    same = abs(w - w_s) <= max(dw, a.w_err) and abs(A - a.A) <= max(dA, a.A_err)
    log(f"{a.label}, {a.ncoef} coefficients")
    log(f"  S1:     w {w:.6f} +- {dw:.6f}, x {x:.4f} +- {dx:.4f}, A {A:.6f} +- {dA:.6f}")
    log(f"  solves: w {w_s:.6f} +- {a.w_err:.1g}, A {a.A:.6f} +- {a.A_err:.1g}")
    log(f"  S1 - solves: w {w - w_s:+.6f}, A {A - a.A:+.6f}")
    log("SAME ZERO" if same else "OTHER")
    return 0 if same else 1


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    z = sub.add_parser("zero")
    z.add_argument("--data", required=True)
    z.add_argument("--nodes", required=True)
    z.add_argument("--x0", required=True)
    z.add_argument("--bracket")
    z.add_argument("--ncoef")
    z.add_argument("--out")
    z.add_argument("--csv")
    z.add_argument("--label", default="")
    r = sub.add_parser("reproduce")
    r.add_argument("--data", required=True)
    r.add_argument("--ref", required=True)
    r.add_argument("--tol", type=float, default=1e-12)
    r.add_argument("--mutate")
    s = sub.add_parser("spread")
    s.add_argument("--json", required=True)
    pl = sub.add_parser("planted")
    pl.add_argument("--family", required=True, choices=["kummer", "arc", "arcq"])
    pl.add_argument("--wp", required=True)
    pl.add_argument("--nodes", default="1.18,1.19,1.20")
    pl.add_argument("--x0", default="19+0.1j")
    pl.add_argument("--bracket")
    pl.add_argument("--ncoef", default="17,20,23,27")
    pl.add_argument("--seeds", default="1,2,3,4,5,6,7,8,9,10")
    pl.add_argument("--noise", type=float, default=1e-12)
    pl.add_argument("--zero", type=int, choices=[3, 4], default=3)
    pl.add_argument("--fit")
    pl.add_argument("--mutate")
    pl.add_argument("--out")
    pl.add_argument("--csv")
    pl.add_argument("--label", default="")
    ft = sub.add_parser("fit")
    ft.add_argument("--family", required=True, choices=["kummer", "arc"])
    ft.add_argument("--data", required=True)
    ft.add_argument("--nodes", default="1.18,1.19,1.20")
    ft.add_argument("--ncoef")
    ft.add_argument("--out", required=True)
    v = sub.add_parser("verdict")
    v.add_argument("--csv", required=True)
    v.add_argument("--label", required=True)
    v.add_argument("--ncoef", type=int, required=True)
    for k in ("--w", "--w_err", "--A", "--A_err"):
        v.add_argument(k, type=float, required=True)
    v.add_argument("--mutate")
    for q in (z, pl):
        q.add_argument("--method", choices=["lapl", "da"], default="lapl")
    for q in (z, r, s, pl, ft, v):
        q.add_argument("--procs", type=int, default=4)
        q.add_argument("--cache")
    a = p.parse_args(argv)
    low_priority()
    mp.mp.dps = lapl.DPS

    def log(s):
        print(s, flush=True)

    runner = Runner(a.procs, a.cache, log)
    try:
        return {"zero": cmd_zero, "reproduce": cmd_reproduce, "spread": cmd_spread,
                "planted": cmd_planted, "fit": cmd_fit, "verdict": cmd_verdict}[a.cmd](a, runner, log)
    finally:
        runner.close()


if __name__ == "__main__":
    sys.exit(main())
