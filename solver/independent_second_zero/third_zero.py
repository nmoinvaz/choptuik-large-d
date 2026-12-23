"""The third and fourth zeros of the amplitude series S1 by lapl.py's approximants (issue #1326).

    python3 third_zero.py zero --data DIR[,DIR...] --nodes 1.18,1.19,1.20 --x0 19+0.1j [--bracket 1.18,1.20]
        [--ncoef 23[,27]] [--procs 4] [--cache DIR] [--out FILE.json] [--csv FILE.csv --label TEXT]
    python3 third_zero.py reproduce --data DIR --ref SECOND_ZERO.json [--mutate=noise:1e-9] [--procs 4]
    python3 third_zero.py csv --cache DIR [--procs 4]  (writes third_zero_results.csv, see CSV below)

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

The CSV (third_zero_results.csv) is written by `python3 third_zero.py csv --data ...`; see the csv subcommand.
"""
import argparse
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
        else:
            ct, info = lapl.pade_extend(c, *deg, NSER)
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


def node_records(runner, sigstrs, x0, ncoef):
    """{w: [record]} for the approximants of ncoef-2..ncoef coefficients, A2 applied with the radius of ncoef"""
    tasks, meta = [], []
    for w, strs in sigstrs.items():
        for nd in (ncoef, ncoef - 1, ncoef - 2):
            for kind, deg in members_for(nd):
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
        if r["growth"] is not None and not mp.mpf(r["growth"]) <= mp.mpf("1.25") * abs(zeta[w]):
            why.append(f"A2 growth {float(r['growth']):.4g}")
        rec = {"kind": kind, "deg": deg, "nd": nd, "why": why, "ok": not why and "x1" in r}
        if "x1" in r:
            rec["x1"] = r["x1"]
        out[w].append(rec)
    return out, {w: [float(z.real), float(z.imag)] for w, z in zeta.items()}


def set_list(ncoef):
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


def estimate(runner, sigstrs, x0, ncoef, nodes, bracket):
    recs, zeta = node_records(runner, sigstrs, x0, ncoef)
    res = {"ncoef": ncoef, "nodes": nodes, "x0": [x0.real, x0.imag], "bracket": bracket, "zeta_ds": zeta,
           "records": recs, "sets": {}}
    for name, kind, nds in set_list(ncoef):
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
        res = estimate(runner, {w: sig[w][:n] for w in nodes}, complex_arg(a.x0), n, nodes, bracket)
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
    for q in (z, r):
        q.add_argument("--procs", type=int, default=4)
        q.add_argument("--cache")
    a = p.parse_args(argv)
    low_priority()
    mp.mp.dps = lapl.DPS

    def log(s):
        print(s, flush=True)

    runner = Runner(a.procs, a.cache, log)
    try:
        return {"zero": cmd_zero, "reproduce": cmd_reproduce}[a.cmd](a, runner, log)
    finally:
        runner.close()


if __name__ == "__main__":
    sys.exit(main())
