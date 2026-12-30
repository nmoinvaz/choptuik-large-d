"""The edge of a one-parameter family of null-cone runs by the first departure of the central swings (#1331).

    python3 near_null_edge.py selftest [--mutate=NAME]   the rule on planted peak series with a known edge
    python3 near_null_edge.py run SPEC N OUT P...        the rule at the strengths P (jsonl records, one per run)
    python3 near_null_edge.py scan SPEC N LO HI NP OUT [PROCS]   NP strengths on a uniform grid
    python3 near_null_edge.py tune SPEC N LO HI TOL OUT [PROCS]  k-section between two strengths of different sides
    python3 near_null_edge.py edges OUT.jsonl...         the sides along p, the edges and the periods on each side
    python3 near_null_edge.py rerun RECORDS.csv SPEC N OUT [PLO PHI]   the rule at the p of the stored runs of a spec
    python3 near_null_edge.py factors OUT.jsonl...       where the edges lie for other factors and plateau widths
    python3 near_null_edge.py relabel OUT.jsonl...       the stored series without and with the level condition
    python3 near_null_edge.py table CSV OUT.jsonl...     the edges of each (spec, N) under the gates 0.02, ln F and 0.06, to
                                                         data/near_null_edges.csv, with the number of runs left undecided

A swing is the stretch of the central field phi_r(0) between two consecutive zeros, and its peak is the maximum over it
of max_r (1 - g) (the program's omg_max column). On an echoing solution every swing has the same peak. The rule:

    peaks  P_1 ... P_m of the complete swings (the stretch before the first zero is dropped, since the data start at an
           arbitrary phase; the stretch after the last zero counts only when the run ended in a black hole, with its
           peak up to the last step)
    too_few      m < NMIN (4), no decision
    plateau      the first k with |ln(P_k / P_k-1)| <= EPS (EPS = ln F, so a steady drift never passes as a plateau and then as a departure); without one the run has not echoed, no
                 decision (no_plateau)
    departure    the first swing j > k with |ln(P_j / P_j-1)| > ln F (F = 1.05); higher: collapse, lower: fade
    level        the plateau's peak is at least LEVEL (0.5) of the largest earlier peak, so a fade that has fallen and sits
                 flat at its bottom is no echo
    none         no departure in the series, no decision (the run is continued while the run can be)

The decision depends only on the swings up to the departure, so a run that is stopped later gives the same side.
SPEC is a spec of near_null.Maker (gaussN, s1:BUMP:CONT, ...) or FIXED:BASE:P0 (below).
"""
import json
import os
import sys
import tempfile
import numpy as np
import near_null as nn

NMIN = 4
FACTOR = 1.05
EPS_PLATEAU = float(np.log(FACTOR))
NPLAT = 1
LEVEL = 0.5
STAGES = (12, 20, 32, 48)


class Fixed(nn.Maker):
    """FIXED:s1:a:1:0.1 is (1 + q) (cone + S p0 h): the whole data with a fixed bump p0 of the base spec's family,
    scaled by 1 + q (the strength tuned)"""

    def __init__(self, spec, K=4000):
        _, *rest = spec.split(":")
        super().__init__(":".join(rest[:3]), K)
        self.p0 = float(rest[3])
        self.spec = spec

    def write(self, q, path):
        nn.write_data(path, self.n, self.r, (1.0 + q) * (self.phi + self.S * self.p0 * self.h), rcut=self.R1)


def maker(spec):
    """the base cones are read from NULL_BASE_DIR (default near_null.STORE) with NULL_BASE_K nodes (default 4000)"""
    nn.STORE = os.environ.get("NULL_BASE_DIR", nn.STORE)
    K = int(os.environ.get("NULL_BASE_K", "4000"))
    return Fixed(spec, K) if spec.startswith("FIXED:") else nn.Maker(spec, K)


def swing_peaks(u, phir0, omg, ended_bh, mutate=None):
    """(zeros, peaks) from the rows of a run: the zeros of phi_r(0) (linear in the sample) and the peak of omg of each
    complete swing, plus the last stretch when the run ended in a black hole"""
    u, phir0, omg = np.asarray(u), np.asarray(phir0), np.asarray(omg)
    idx = np.where(np.signbit(phir0[1:]) != np.signbit(phir0[:-1]))[0]
    zeros = [float(u[i] + (u[i + 1] - u[i]) * phir0[i] / (phir0[i] - phir0[i + 1])) for i in idx]
    edges = [int(i) + 1 for i in idx]
    peaks = [float(omg[a:b].max()) for a, b in zip(edges, edges[1:])]
    if ended_bh and edges:
        peaks.append(float(omg[edges[-1]:].max()))
    return zeros, peaks


def first_departure(peaks, factor=FACTOR, eps=EPS_PLATEAU, nmin=NMIN, nplat=NPLAT, level=LEVEL, mutate=None):
    """the rule of the header: a dict with side 'collapse', 'fade' or None, why (the reason for None), j (the departing
    swing, counted from 1 over the peaks) and ratio (P_j / P_j-1)"""
    m = len(peaks)
    if m < nmin:
        return {"side": None, "why": "too_few"}
    lr = np.diff(np.log(np.asarray(peaks)))
    if mutate == "factor":
        factor = 1.0
    if mutate == "wide":
        eps = float(np.log(1.06))
    if mutate == "nolevel":
        level = 0.0
    k0 = None
    for k in range(nplat - 1, len(lr)):
        if all(abs(x) <= eps for x in lr[k - nplat + 1:k + 1]) and peaks[k + 1] >= level * max(peaks[:k + 1]):
            k0 = k
            break
    if mutate == "noplateau":
        k0 = -1
    if k0 is None:
        return {"side": None, "why": "no_plateau"}
    hits = [j for j in range(k0 + 1, len(lr)) if abs(lr[j]) > np.log(factor)] if mutate != "nodrop" else [
        j for j in range(len(lr)) if abs(lr[j]) > np.log(factor)]
    if not hits:
        return {"side": None, "why": "none"}
    j = hits[-1] if mutate == "last" else hits[0]
    side = "collapse" if lr[j] > 0 else "fade"
    if mutate == "sign":
        side = "fade" if side == "collapse" else "collapse"
    return {"side": side, "j": j + 2, "ratio": float(np.exp(lr[j])), "plat": float(peaks[k0 + 1])}


def rows_of(csv):
    d = np.genfromtxt(csv, delimiter=",", names=True)
    return d["u"], d["phir0"], d["omg_max"]


def run_rule(mk, p, N, work, stages=STAGES, every=20):
    """one strength: runs the program with the zero cap raised stage by stage until the rule decides (a black hole ends
    the run by itself), no dispersal stop; returns the record"""
    os.makedirs(work, exist_ok=True)
    tag = "%s_N%d_%.17g" % (mk.spec.replace(":", "_"), N, p)
    d = os.path.join(work, tag + ".txt")
    mk.write(p, d)
    rec = None
    try:
        for nz in stages:
            r = nn.run_cone(d, tag, work, adapt=N, theta=0.3, bh=0.9, disp=0.0, umax=30.0, nzero=nz, every=every)
            u, ph, om = rows_of(r["csv"])
            os.remove(r["csv"])
            zeros, peaks = swing_peaks(u, ph, om, r["verdict"] == "black_hole")
            dec = first_departure(peaks)
            rec = dict(spec=mk.spec, N=N, p=p, verdict=r["verdict"], u=r["u"], steps=r["steps"], regrids=r["regrids"],
                       nzero=nz, zeros=zeros, peaks=peaks, **dec)
            if dec["side"] or r["verdict"] != "zeros":
                break
    finally:
        os.remove(d)
    return rec


def side_run(mk, N, out, work):
    def f(p):
        rec = run_rule(mk, p, N, work)
        with open(out, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        print("%.17g %s %s j=%s peaks %d zeros %d u=%.6f" % (p, rec["side"], rec.get("why", ""), rec.get("j"),
                                                          len(rec["peaks"]), len(rec["zeros"]), rec["u"]), flush=True)
        return rec
    return f


SHORT = {"collapse": "bh", "fade": "dis"}


def run_main(args):
    from concurrent.futures import ThreadPoolExecutor
    spec, N, out = args[0], int(args[1]), args[2]
    ps = [float(a) for a in args[3:]]
    f = side_run(maker(spec), N, out, os.path.dirname(os.path.abspath(out)) + "/work")
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(f, ps))


def scan_main(args):
    from concurrent.futures import ThreadPoolExecutor
    spec, N, lo, hi, npts, out = args[0], int(args[1]), float(args[2]), float(args[3]), int(args[4]), args[5]
    procs = int(args[6]) if len(args) > 6 else 4
    f = side_run(maker(spec), N, out, os.path.dirname(os.path.abspath(out)) + "/work")
    with ThreadPoolExecutor(procs) as ex:
        recs = list(ex.map(f, [float(p) for p in np.linspace(lo, hi, npts)]))
    print(" ".join("%g:%s" % (r["p"], r["side"] or r["why"]) for r in recs))


def tune_main(args):
    spec, N, lo, hi, tol, out = args[0], int(args[1]), float(args[2]), float(args[3]), float(args[4]), args[5]
    procs = int(args[6]) if len(args) > 6 else 4
    f = side_run(maker(spec), N, out, os.path.dirname(os.path.abspath(out)) + "/work")
    r = nn.ksect(lambda p: SHORT.get(f(p)["side"]), lo, hi, procs, tol, 60,
                 log=lambda a, b: print("bracket %.17g %.17g" % (a, b), flush=True))
    print("final %.17g %.17g" % (r[0], r[1]))


def load(files):
    recs = []
    for path in files:
        recs += [json.loads(line) for line in open(path)]
    return sorted(recs, key=lambda r: (r["spec"], r["N"], r["p"]))


def edges_of(recs):
    """(p_lo, p_hi, side below, side above) for each neighbor pair of different sides, in p order"""
    ok = [r for r in recs if r["side"]]
    return [(a["p"], b["p"], a["side"], b["side"]) for a, b in zip(ok, ok[1:]) if a["side"] != b["side"]]


def edges_main(args):
    recs = load(args)
    groups = {}
    for r in recs:
        groups.setdefault((r["spec"], r["N"]), []).append(r)
    for (spec, N), rs in groups.items():
        kinds = {}
        for r in rs:
            kinds[r["side"] or r["why"]] = kinds.get(r["side"] or r["why"], 0) + 1
        print("%s N %d runs %d %s" % (spec, N, len(rs), kinds))
        for lo, hi, a, b in edges_of(rs):
            print("  edge %.12g .. %.12g (width %.3g) %s -> %s" % (lo, hi, hi - lo, a, b))
            for r in rs:
                if r["p"] in (lo, hi):
                    d = nn.half_periods(r["zeros"]) if len(r["zeros"]) >= 3 else []
                    print("    p %.12g %s j=%s Delta %s" % (r["p"], r["side"], r["j"], ["%.4f" % x for x in d]))


def factors_main(args):
    """for each factor and plateau width, the edges of the stored peaks"""
    recs = load(args)
    groups = {}
    for r in recs:
        groups.setdefault((r["spec"], r["N"]), []).append(r)
    for (spec, N), rs in groups.items():
        for F in (1.03, 1.05, 1.1, 1.25):
            for eps in (0.02, 0.05, 0.06):
                for nplat in (1, 2):
                    for r in rs:
                        r["side"] = first_departure(r["peaks"], F, np.log(1 + eps), nplat=nplat)["side"]
                    es = edges_of(rs)
                    print("%s N %d F %.2f eps %.3f nplat %d undecided %d of %d edges %s" % (
                        spec, N, F, eps, nplat, sum(r["side"] is None for r in rs), len(rs),
                        ["%.10g..%.10g" % (a, b) for a, b, _, _ in es]))


GATES = (0.02, EPS_PLATEAU, 0.06)


def table_main(args):
    """data/near_null_edges.csv: per (spec, N) and plateau gate, the runs, the undecided runs and every edge"""
    out, recs = args[0], load(args[1:])
    groups = {}
    for r in recs:
        groups.setdefault((r["spec"], r["N"]), []).append(r)
    lines = ["spec,N,gate,runs,undecided,n_edges,edges"]
    for (spec, N), rs in sorted(groups.items()):
        for gate in GATES:
            for r in rs:
                r["side"] = first_departure(r["peaks"], FACTOR, gate)["side"]
            es = edges_of(rs)
            lines.append("%s,%d,%.4f,%d,%d,%d,%s" % (spec, N, gate, len(rs), sum(r["side"] is None for r in rs), len(es),
                                                  ";".join("%.10g..%.10g" % (a, b) for a, b, _, _ in es)))
    open(out, "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


def relabel_main(args):
    """the stored series relabeled without and with the level condition: every changed label, every edge under both, the
    plateau peaks beside the peaks of the echo at p = 0; exits 2 when an edge moves"""
    recs = load(args)
    groups = {}
    for r in recs:
        groups.setdefault((r["spec"], r["N"]), []).append(r)
    moved = changed = 0
    for (spec, N), rs in groups.items():
        old = [first_departure(r["peaks"], level=0.0) for r in rs]
        new = [first_departure(r["peaks"]) for r in rs]
        eo = edges_of([dict(r, side=o["side"]) for r, o in zip(rs, old)])
        en = edges_of([dict(r, side=n["side"]) for r, n in zip(rs, new)])
        plat = [n["plat"] for n in new if n["side"]]
        print("%s N %d runs %d undecided without %d with %d" % (
            spec, N, len(rs), sum(o["side"] is None for o in old), sum(n["side"] is None for n in new)))
        for r, o, n in zip(rs, old, new):
            if o["side"] != n["side"]:
                changed += 1
                print("  changed p %.12g %s -> %s peaks %s" % (r["p"], o["side"], n["side"],
                                                              " ".join("%.5f" % x for x in r["peaks"])))
        same = [(a, b) for a, b, _, _ in eo] == [(a, b) for a, b, _, _ in en]
        moved += not same
        print("  edges without %s" % ["%.10g..%.10g" % (a, b) for a, b, _, _ in eo])
        print("  edges with    %s  %s" % (["%.10g..%.10g" % (a, b) for a, b, _, _ in en], "same" if same else "MOVED"))
        if plat:
            print("  plateau peaks of the decided runs %.5f .. %.5f" % (min(plat), max(plat)))
        for r in rs:
            if r["p"] == 0 and spec == "s1:c:1":
                print("  echo of solution 1 from the base cone, p = 0: peaks %s" % " ".join("%.5f" % x for x in r["peaks"]))
    print("labels changed %d, groups with a moved edge %d" % (changed, moved))
    sys.exit(2 if moved else 0)


def rerun_main(args):
    """the rule at the p of the stored runs of SPEC at N in RECORDS.csv (solver/matter/data/near_null.csv), with the
    stored verdict next to the side"""
    import csv
    from concurrent.futures import ThreadPoolExecutor
    path, spec, N, out = args[0], args[1], int(args[2]), args[3]
    plo, phi = (float(args[4]), float(args[5])) if len(args) > 5 else (-np.inf, np.inf)
    old = {}
    for row in csv.DictReader(open(path)):
        if row["spec"] == spec and int(row["N"]) == N and plo <= float(row["p"]) <= phi:
            old[float(row["p"])] = row["verdict"]
    f = side_run(maker(spec), N, out, os.path.dirname(os.path.abspath(out)) + "/work")
    with ThreadPoolExecutor(4) as ex:
        recs = list(ex.map(f, sorted(old)))
    for r in recs:
        print("p %.12g stored %s rule %s" % (r["p"], old[r["p"]], r["side"] or r["why"]))


def planted_peaks(delta, K=30, p0=0.05):
    """peaks p0 exp(delta_k) of K swings"""
    return [p0 * float(np.exp(np.clip(delta(k), -50.0, 50.0))) for k in range(1, K + 1)]


def selftest(mutate=None):
    """planted series with a known edge. T1: one growing mode of amplitude s (p - p*) (s = +1 and -1), e^(k ln 13.3)
    per swing: the sides are collapse above p* for s = +1 and below for s = -1, and k-section on the rule finds p* to
    1e-9. T2: the same with a decaying transient of the opposite sign (3e-2, e^(-0.5 k) per swing) and noise 1e-4:
    the same edge. T3: three modes, a real one, a pair turning by 2.357 rad per swing and a slower real one, with edges at
    the zero of the departure swing's increment: at least two edges are found, and on each
    side of each edge the rule's side is the sign of the planted increment at the swing it reports (the formula is
    evaluated directly, not through the rule), and the sides differ. T4: prefix property: cutting a series after its
    departure gives the same side. T5: too few swings and no plateau give no side. The mutations break the rule:
    sign, factor (F = 1), noplateau, last (the last departure), nodrop (no plateau gate)"""
    ok = True

    def check(name, cond):
        nonlocal ok
        print("%-62s %s" % (name, "ok" if cond else "FAILED"))
        ok = ok and bool(cond)

    G = 13.3
    rng = np.random.default_rng(1331)
    noise = 1e-4 * rng.standard_normal(60)

    def side(delta, p, trans=0.0, nz=False, K=30):
        pk = planted_peaks(lambda k: delta(p, k) + trans * np.exp(-0.8 * k) + (noise[k - 1] if nz else 0.0), K)
        return first_departure(pk, mutate=mutate)["side"]

    def edge(f, lo, hi):
        flo = f(lo)
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if f(mid) == flo:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    for s in (1, -1):
        pstar = 0.3719
        d1 = lambda p, k: s * 1e-9 * (p - pstar) * G ** k
        sd = {1: ("fade", "collapse"), -1: ("collapse", "fade")}[s]
        check("T1 s=%+d: sides below and above" % s, side(d1, pstar - 0.01) == sd[0] and side(d1, pstar + 0.01) == sd[1])
        e = edge(lambda p: side(d1, p), pstar - 0.01, pstar + 0.01)
        check("T1 s=%+d: edge at p* to 1e-9" % s, abs(e - pstar) < 1e-9)
        e = edge(lambda p: side(d1, p, -0.5 * s, True), pstar - 0.01, pstar + 0.01)
        check("T2 s=%+d: edge with transient and noise to 1e-6" % s, abs(e - pstar) < 1e-6)

    c = [-3.3e-11, -3.2e-9, -1.2e-10]
    ps = [0.3242, 0.3486, 0.5107]

    def d3(p, k):
        return (c[0] * (p - ps[0]) * G ** k + c[1] * (p - ps[1]) * 10.0 ** k * np.cos(2.357 * k + 0.7)
                + c[2] * (p - ps[2]) * 7.0 ** k)

    grid = np.linspace(-0.2, 1.0, 2401)
    sides = [side(d3, p) for p in grid]
    found = [(grid[i], grid[i + 1]) for i in range(len(grid) - 1) if sides[i] and sides[i + 1] and sides[i] != sides[i + 1]]
    good, zero_kind = 0, 0
    for a_, b_ in found:
        e = edge(lambda p: side(d3, p), a_, b_)
        js, signs = [], []
        for p in (e - 1e-9, e + 1e-9):
            r = first_departure(planted_peaks(lambda k: d3(p, k)), mutate=mutate)
            js.append(r["j"])
            signs.append("collapse" if d3(p, r["j"]) > d3(p, r["j"] - 1) else "fade")
        good += signs[0] != signs[1] and signs == [first_departure(planted_peaks(lambda k: d3(p, k)), mutate=mutate)["side"]
                                                    for p in (e - 1e-9, e + 1e-9)]
        zero_kind += js[0] == js[1]
    print("    T3 edges: %d, with the same departure swing on both sides (a zero of the increment; the others are a change of swing): %d" % (len(found), zero_kind))
    check("T3: three modes give at least two edges (%d)" % len(found), len(found) >= 2)
    check("T3: each edge flips the side the planted increments give", good == len(found))

    pk = planted_peaks(lambda k: 1e-11 * G ** k)
    full = first_departure(pk)
    cut = first_departure(pk[:full["j"]]) if full["side"] else None
    check("T4: a series cut after the departure gives the same side", full["side"] and cut and cut["side"] == full["side"])
    check("T5: too few swings gives no side", first_departure([0.05, 0.05, 0.05])["side"] is None)
    check("T5: no plateau gives no side", first_departure([0.05, 0.06, 0.05, 0.06, 0.05, 0.06])["side"] is None)
    check("T5: a flat series gives no side", first_departure([0.05] * 12)["side"] is None)
    bottom = [0.0541, 0.0495, 0.0391, 0.012, 0.0115, 0.0211, 0.0211, 0.0005]
    r = first_departure(bottom, mutate=mutate)
    print("    fade with a flat bottom: side %s, why %s" % (r["side"], r.get("why")))
    check("T7: a fall to a flat bottom is no echo and no side", r["side"] is None)
    check("T7: the same fall after an echo of 0.05 is a fade", first_departure([0.05, 0.05, 0.05] + bottom[3:], mutate=mutate)["side"] == "fade")
    for g in (1.045, 1.055, 1.5):
        drift = [0.05 * g ** k for k in range(12)]
        r = first_departure(drift, mutate=mutate)
        print("    steady drift %.3f per swing: side %s, why %s" % (g, r["side"], r.get("why")))
        check("T6: a steady drift of %.1f %% per swing is no echo and no side" % (100 * (g - 1)), r["side"] is None)
        r = first_departure(drift[::-1], mutate=mutate)
        check("T6: the same drift downward is no side (%.1f %%)" % (100 * (g - 1)), r["side"] is None)
    return ok


if __name__ == "__main__":
    args = sys.argv[1:]
    mut = None
    for a in list(args):
        if a.startswith("--mutate="):
            mut = a.split("=", 1)[1]
            args.remove(a)
    cmds = {"run": run_main, "scan": scan_main, "tune": tune_main, "edges": edges_main, "rerun": rerun_main,
            "factors": factors_main, "relabel": relabel_main, "table": table_main}
    if args[:1] == ["selftest"]:
        ok = selftest(mut)
        print("all checks passed" if ok else "CHECK FAILED")
        sys.exit(0 if ok else 1)
    if args and args[0] in cmds:
        cmds[args[0]](args[1:])
        sys.exit(0)
    print(__doc__)
    sys.exit(2)
