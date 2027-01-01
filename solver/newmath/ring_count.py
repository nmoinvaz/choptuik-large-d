#!/usr/bin/env python3
"""ring_count.py: how many pairs of light rings do solutions 4 and 5 have, and where does each pair end? (#1335; notes/RING_COUNT.md)

A ring is a closed ray of the half-echo map, stable when |trace| < 2; its rotation number is the turns of a tangent vector of the linearized return map over the
half echo, counted as in ring_resonance.py (clockwise, whole turns kept).  A pair m is known by its unstable ray, whose rotation number is the whole number m and
whose trace is above 2; the other ring of the pair has rotation number between m and m + 1/2 when it is born.  The pair m = 0 has the most unstable ray.

    ring_count.py selftest [--mutate=wrap|sense|order]      the rotation number of a chain of 2 x 2 maps with a known winding, for the trace above 2, below -2 and between
    ring_count.py rt ROWS.csv --solution=K --bg=DIR [--out=CSV]   the rotation number of every ring of a ring_map.py table (DIR holds the state samples)
    ring_count.py flow --solution=K --tables=DIR,DIR --Ds=D,D,.. --seeds=D:X:P,.. [--nets=D:n,..] [--out=CSV]   the rings of flow tables DIR/sK_D_G1.npz, each seed
                                                      (X, P at its D) and each net ring followed through the list of D by continuation of its nodes
    ring_count.py net TABLE.npz --solution=K --D=D --n=300 [--xlo --xhi --plo --pmax] [--out=CSV]   every ring that a net of n x n starts finds in one flow table (a window of the
                                                      (X, P) plane with the options)
    ring_count.py merge A.csv B.csv .. --out=CSV     the tables in one, a ring once, with the rings and index sum per D
    ring_count.py fold ROWS.csv [--known=CSV] [--log] [--out=CSV] [--mutate=bracket]   the end of each pair: the zero of the squared ray separation by the
                                                      polynomial of order 1, 2, 3 through the last D that hold both rings, and the bracket with the next stored D

    ring_count.py ends --rings=ring_count_rings.csv --out=ring_count_ends.csv [--mutate=drop|reference]   the table of ends: fold, bracket, partner rotation, reference
    ring_count.py table --rings=CSV --solution=K --Ds=D,D,..   the rings at those D with turns, trace and rotation number, as a markdown table
    ring_count.py swings --bg=DIR [--out=CSV] [--mutate=order]   n of the averaged ring of solution 4 at each stored D (ring_count_swings.csv)
    ring_count.py svg [--check] [--mutate=shift]      ring_count.svg from ring_count_rings.csv and ring_count_ends.csv

Every command exits 0, or prints a FAIL line and exits 1.  Float64 only.  Needs numpy, scipy.
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
MUT = KW.get("mutate")
FAILS = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f": {detail}" if detail else ""), flush=True)
    if not ok:
        FAILS.append(name)


def finish():
    print("FAILED: " + ", ".join(FAILS) if FAILS else "all checks passed")
    sys.exit(1 if FAILS else 0)


def rotation_number(M, f):
    """rotation number (clockwise turns) of the monodromy M whose first basis vector turned f turns clockwise: the whole turns from f, the rest from M"""
    tr = M[0, 0] + M[1, 1]
    if tr > 2:
        return float(round(f))
    if tr < -2:
        return round(f - 0.5) + 0.5
    th = math.acos(max(-1.0, min(1.0, tr / 2))) / (2 * np.pi)
    frac = th if M[1, 0] < 0 else 1 - th
    return frac + round(f - frac)


def chain_rotation(J):
    """the product of the maps J (seg, 2, 2) of the flow's (ln X, ln P), the turns of e1 through them followed piece by piece, and the rotation number.  Those
    coordinates run the other way from the (x, y) of ring_resonance, so the second coordinate is reflected first"""
    R = np.diag([1.0, -1.0])
    if MUT == "sense":
        R = np.eye(2)
    Phi = np.eye(2)
    v = np.array([1.0, 0.0])
    turn = 0.0
    for Ji in J:
        Ji = R @ Ji @ R
        w = Ji @ v
        d = math.atan2(w[1], w[0]) - math.atan2(v[1], v[0])
        if MUT != "wrap":
            d = (d + math.pi) % (2 * math.pi) - math.pi
        turn -= d
        v = w / np.linalg.norm(w)
        Phi = Ji @ Phi
    f = turn / (2 * np.pi)
    return Phi, f, rotation_number(Phi, f)


def rot(a):
    return np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])


def planted_chain(psi_end, lam, seg, shear=0.0):
    """maps R(psi_{j+1}) D_j R(-psi_j) with psi_j = psi_end j / seg: the product is R(psi_end) D^seg, and e1 turns psi_end / 2 pi when D is diagonal with a long e1 axis"""
    psi = psi_end * np.arange(seg + 1) / seg
    D = np.diag([math.exp(lam), math.exp(-lam)])
    S = np.array([[1.0, shear], [0.0, 1.0]])
    return np.array([rot(psi[j + 1]) @ S @ D @ np.linalg.inv(S) @ rot(-psi[j]) for j in range(seg)])


# ------------------------------------------------------------------------------------------------ rings of the flow tables (solution 5)
def flow_nodes(M, z, seg, s0=0.0, nsteps=640):
    """the ln X, ln P of the ray from z at the seg pieces of the half period, by integrating it"""
    import flow_rings as FR
    ln = np.zeros((seg, 2))
    cur = np.log(np.asarray(z, float))
    for j in range(seg):
        ln[j] = cur
        end, _ = FR.half(M, np.exp(cur)[:, None], s0 + j * M.h / seg, nsteps // seg, T=M.h / seg)
        cur = np.log(end[:, 0])
    return ln


def flow_solve(M, ln, s0=0.0, it=60, nsteps=640):
    """multiple shooting from the nodes ln (seg, 2): the closed ray with its turns, trace, rotation number, or None"""
    import flow_rings as FR
    seg = len(ln)
    nseg = nsteps // seg
    np.seterr(all="ignore")

    def resid(ln):
        le, J, ang, lo, hi = FR.segments(M, ln, s0, seg, nseg)
        return le - np.roll(ln, -1, axis=0), J, ang, lo, hi

    if not np.isfinite(ln).all():
        return None
    F, J, ang, lo, hi = resid(ln)
    for _ in range(it):
        if not np.isfinite(F).all():
            return None
        if np.abs(F).max() < 1e-11:
            break
        A = np.zeros((2 * seg, 2 * seg))
        for j in range(seg):
            A[2 * j:2 * j + 2, 2 * j:2 * j + 2] = J[j]
            k = (j + 1) % seg
            A[2 * j:2 * j + 2, 2 * k:2 * k + 2] -= np.eye(2)
        try:
            dl = -np.linalg.solve(A, F.ravel()).reshape(seg, 2)
        except np.linalg.LinAlgError:
            return None
        t = 1.0
        while t > 1e-4:
            Fn = resid(ln + t * dl)[0]
            if np.isfinite(Fn).all() and np.abs(Fn).max() < (1 - 1e-4 * t) * np.abs(F).max():
                break
            t /= 2
        else:
            return None
        ln = ln + t * dl
        F, J, ang, lo, hi = resid(ln)
    else:
        return None
    Phi, f, rn = chain_rotation(J)
    z = np.exp(ln[0])
    return dict(X=float(z[0]), P=float(z[1]), turns=float(ang.sum() / (2 * np.pi)), trace=float(np.trace(Phi)), det=float(np.linalg.det(Phi)), f=float(f),
                rotation=float(rn), residual=float(np.abs(F).max()), xmin=float(lo), xmax=float(hi), nodes=ln)


def flow_net(M, n, xlo, pmax, reach=5.0, s0=0.0, xhi=0.99, plo=1.0):
    """every closed ray that a net of n x n starts in (ln X, ln P) gives, by the cell-wise linearized fixed point then multiple shooting (flow_rings.rings with a
    lower X limit xlo and a P limit pmax)"""
    import flow_rings as FR
    np.seterr(all="ignore")
    lx = np.linspace(math.log(xlo), math.log(xhi), n)
    lp = np.linspace(math.log(plo), math.log(pmax), n)
    A, B = np.meshgrid(lx, lp, indexing="ij")
    l0 = np.stack([A.ravel(), B.ravel()])
    e, _ = FR.half(M, np.exp(l0), s0, 100)
    F = (np.log(e) - l0).reshape(2, n, n)
    hx, hp = lx[1] - lx[0], lp[1] - lp[0]
    ok = np.isfinite(F).all(0)
    found, starts = [], []
    for i in range(1, n - 1):
        for j in range(1, n - 1):
            if not ok[i - 1:i + 2, j - 1:j + 2].all():
                continue
            J = np.array([[F[0, i + 1, j] - F[0, i - 1, j], F[0, i, j + 1] - F[0, i, j - 1]],
                          [F[1, i + 1, j] - F[1, i - 1, j], F[1, i, j + 1] - F[1, i, j - 1]]]) / np.array([[2 * hx, 2 * hp]] * 2)
            if abs(np.linalg.det(J)) < 1e-12:
                continue
            dl = -np.linalg.solve(J, F[:, i, j])
            if abs(dl[0]) < reach * hx and abs(dl[1]) < reach * hp:
                starts.append((lx[i] + dl[0], lp[j] + dl[1]))
    print(f"{len(starts)} starts", flush=True)
    flow_net.starts = len(starts)
    tried = []
    for a, b in starts:
        if any(abs(a - c) < 0.02 and abs(b - d) < 0.02 for c, d in tried):
            continue
        tried.append((a, b))
        r = flow_solve(M, flow_nodes(M, (math.exp(a), math.exp(b)), 16, nsteps=640), nsteps=640)
        if r and r["residual"] < 1e-9 and abs(r["det"] - 1) < 1e-3 and not any(same_ring(r, f) for f in found):
            found.append(r)
            print(f"  found X {r['X']:.6g} P {r['P']:.6g} trace {r['trace']:.6g} rotation {r['rotation']} after {len(tried)} tries", flush=True)
    return found


def same_ring(a, b):
    return abs(a["X"] / b["X"] - 1) < 1e-5 and abs(a["P"] / b["P"] - 1) < 1e-5


def flow_follow(met, Ds, seeds, nets, seg=32, log=print):
    """the rings of a flow solution at the tables met(D) for the falling list Ds: the seeds (D, X, P), each taken at its own D, and the rings of a net at each D of nets, each followed
    down by continuation (its nodes extrapolated in D).  Returns rows: D, branch, found_by, the ring"""
    import flow_rings as FR
    rows, branches, nid = [], [], 0                                          # branch: dict(id, hist [(D, nodes)], how)
    for D in Ds:
        M = FR.Metric(met(D))
        here = []
        for b in branches:
            h = b["hist"]
            tries = []
            if len(h) >= 2:
                (D1, l1), (D2, l2) = h[-1], h[-2]
                tries.append(l1 + (l1 - l2) * (D - D1) / (D1 - D2))
                tries.append(l1 + 0.5 * (l1 - l2) * (D - D1) / (D1 - D2))
            tries.append(h[-1][1].copy())
            r = None
            for ln in tries:
                r = flow_solve(M, ln)
                if r is not None and r["residual"] < 1e-9 and not any(same_ring(r, q) for q, _ in here):
                    break
                r = None
            if r is None:
                log(f"D {D:g} branch {b['id']}: lost")
                b["lost"] = D
                continue
            b["hist"].append((D, r["nodes"]))
            here.append((r, b))
        branches = [b for b in branches if "lost" not in b]
        new = []
        new = [(flow_solve(M, flow_nodes(M, z[1:], seg)), "seed") for z in seeds if z[0] == D]
        if D in nets:
            new += [(r, "net") for r in flow_net(M, *nets[D])]
        for r, how in new:
            if r is not None and not any(same_ring(r, q) for q, _ in here):
                b = dict(id=nid, hist=[(D, r["nodes"])], how=how)
                nid += 1
                branches.append(b)
                here.append((r, b))
        for r, b in here:
            how = b["how"] if len(b["hist"]) == 1 else "followed"
            rows.append(dict(D=D, branch=b["id"], found_by=how, **{k: v for k, v in r.items() if k != "nodes"}))
            log(f"D {D:g} branch {b['id']} {how}: X {r['X']:.6g} P {r['P']:.5g} turns {r['turns']:.5f} trace {r['trace']:.6g} rotation {r['rotation']}")
    return rows


def selftest():
    for m, lam in ((2, 0.8), (3, 1.5), (0, 0.4)):
        J = planted_chain(2 * np.pi * m, lam, 37)
        Phi, f, rn = chain_rotation(J)
        check(f"hyperbolic, trace above 2, {m} turns", abs(np.trace(Phi)) > 2 and rn == m and abs(f - m) < 1e-9, f"trace {np.trace(Phi):.4g} f {f:.6f} rotation {rn}")
    for m, lam in ((1, 0.9), (2, 1.3), (0, 0.6)):
        J = planted_chain(2 * np.pi * (m + 0.5), lam, 41)
        Phi, f, rn = chain_rotation(J)
        check(f"hyperbolic, trace below -2, {m} + 1/2 turns", np.trace(Phi) < -2 and rn == m + 0.5, f"trace {np.trace(Phi):.4g} f {f:.6f} rotation {rn}")
    for turns in (0.37, 1.62, 2.81, 3.13):
        seg = 64
        J = np.array([rot(2 * np.pi * turns / seg)] * seg)
        Phi, f, rn = chain_rotation(J)
        check(f"elliptic, {turns} turns counterclockwise", abs(rn - turns) < 1e-9, f"rotation {rn:.6f} trace {np.trace(Phi):.5f}")
    De, a, b = 3.3711, 40.0, 0.7
    Ds = [De - 0.22, De - 0.17, De - 0.12, De - 0.07]
    fs = [a * (De - d) * (1 + b * (De - d)) for d in Ds]
    for order, tol in ((2, 1e-9), (3, 1e-9), (1, 0.05)):
        e = zero_beyond(Ds, fs, order)
        check(f"planted end {De}: order {order} recovers it", abs(e - De) < tol, f"{e:.6f}")
    if MUT == "order":
        check("control: order 1 on a curved separation must not reach 1e-9", abs(zero_beyond(Ds, fs, 1) - De) < 1e-9)
    finish()


COLS = ["solution", "D", "x", "y", "turns", "trace", "rotation", "kind", "pair", "found_by"]


def kind_of(tr):
    return "stable" if abs(tr) < 2 else ("ray" if tr > 2 else "negative")


def rt_rows():
    """the rings of ROWS.csv (ring_map.py's columns) with the rotation number of each, from the map of the state sample at its own D"""
    import csv
    import ring_resonance as RR
    k = int(KW["solution"])
    sol = RR.Solution(k, KW["bg"])
    out = []
    for r in csv.DictReader(open(ARGS[1])):
        if r["solution"] != str(k):
            continue
        D = float(r["D"])
        q = RR.ring_rotation(sol, D, (float(r["x"]), float(r["y"])), 1.0)
        tr = float(r["trace"])
        bad = abs(q["tr"] - tr) > 1e-3 * max(1.0, abs(tr))
        out.append(dict(solution=k, D=f"{D:.6f}", x=r["x"], y=r["y"], turns=r["turns"], trace=r["trace"], rotation=q["rot"], kind=kind_of(tr), pair="", found_by=r["found_by"] + (" TRACE-MISMATCH" if bad else "")))
    return out


def label_pairs(rows):
    """the pair of each ring: the floor of its rotation number (the ray has m, the other ring m + 1/2 or its stable value between m and m + 1)"""
    for r in rows:
        r["pair"] = int(math.floor(float(r["rotation"]) + 1e-9))
    return rows


def index_sum(rows):
    """sum over the rings of sign(2 - trace); zero when no ring is missing (no ring exists above the last end)"""
    return sum(1 if float(r["trace"]) < 2 else -1 for r in rows)


def cmd_rt():
    import csv
    rows = label_pairs(rt_rows())
    rows.sort(key=lambda r: (float(r["D"]), -int(r["pair"]), float(r["x"])))
    Ds = sorted({r["D"] for r in rows}, key=float)
    for D in Ds:
        here = [r for r in rows if r["D"] == D]
        print(f"D {float(D):g}: {len(here)} rings, index sum {index_sum(here)}, pairs " + " ".join(f"{m}:{sum(1 for r in here if r['pair'] == m)}" for m in sorted({r['pair'] for r in here}, reverse=True)))
    bad = [r for r in rows if "MISMATCH" in r["found_by"]]
    check("trace of the map at the state sample matches the RT trace to 1e-3", not bad, f"{len(bad)} rings differ")
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.DictWriter(h, COLS, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    finish()


def zero_beyond(Ds, fs, order):
    """the first zero above the last D of the polynomial of the given order through the last order + 1 points (exact interpolation in divided differences, no fit); a real root is taken before a complex pair, whose real part is the answer then"""
    d, f = list(Ds[-order - 1:]), list(fs[-order - 1:])
    c = list(f)
    for j in range(1, order + 1):
        for i in range(order, j - 1, -1):
            c[i] = (c[i] - c[i - 1]) / (d[i] - d[i - j])
    p = np.poly1d([c[order]])
    for i in range(order - 1, -1, -1):
        p = p * np.poly1d([1.0, -d[i]]) + c[i]
    roots = sorted((abs(r.imag) > 1e-9 * max(1.0, abs(r)), r.real) for r in np.roots(p) if r.real > Ds[-1] - 1e-12)
    return roots[0][1] if roots else float("nan")


def pair_of(rows):
    """{(solution, m): {D: (ray, partner)}} from rows of ring_count.py rt: the ray has trace above 2 and rotation m, the partner is the other ring of pair m"""
    out = {}
    for r in rows:
        out.setdefault((r["solution"], r["pair"], r["D"]), []).append(r)
    res = {}
    for (k, m, D), g in out.items():
        ray = [r for r in g if r["trace"] > 2 and abs(r["rotation"] - m) < 1e-6]
        oth = [r for r in g if r not in ray]
        if len(ray) == 1 and len(oth) == 1:
            res.setdefault((k, m), {})[D] = (ray[0], oth[0])
    return res


def sep2(ray, oth, log):
    f = math.log if log else (lambda v: v)
    return (f(ray["x"]) - f(oth["x"])) ** 2 + (f(ray["y"]) - f(oth["y"])) ** 2


def read_rows(path):
    import csv
    return [dict(solution=int(r["solution"]), D=float(r["D"]), x=float(r["x"]), y=float(r["y"]), trace=float(r["trace"]), rotation=float(r["rotation"]), pair=int(r["pair"]),
                 turns=float(r["turns"])) for r in csv.DictReader(open(path))]


def cmd_fold():
    """the end of each pair from the stored D that still hold both rings: the zero of the squared ray separation, by two extrapolations, and the bracket with the next stored D"""
    import csv
    rows = read_rows(ARGS[1])
    log = "log" in KW
    known = {}
    if "known" in KW:
        known = {(int(r["solution"]), int(r["pair"])): float(r["D"]) for r in csv.DictReader(open(KW["known"]))}
    alls = sorted({r["D"] for r in rows})
    out = []
    for (k, m), byD in sorted(pair_of(rows).items()):
        Ds = sorted(byD)
        if len(Ds) < 3:
            continue
        fs = [sep2(*byD[D], log) for D in Ds]
        ends = {o: zero_beyond(Ds, fs, o) for o in (1, 2, 3) if len(Ds) > o}
        lin, quad = ends.get(1, float("nan")), ends.get(2, float("nan"))
        nxt = next((d for d in alls if d > Ds[-1] + 1e-9), float("nan"))
        kn = known.get((k, m), float("nan")) + (0.2 if MUT == "bracket" else 0.0)
        e = dict(solution=k, pair=m, D_last_both=Ds[-1], D_next_stored=nxt, end_order1=lin, end_order2=quad, end_order3=ends.get(3, float('nan')), end_known=kn)
        out.append(e)
        cub = e["end_order3"]
        print(f"solution {k} pair {m}: both rings at D {Ds[-3]:g} {Ds[-2]:g} {Ds[-1]:g}, next stored D {nxt:g}; zero of separation^2 by order 1 {lin:.4f}, 2 {quad:.4f}, 3 {cub:.4f}; known {kn:.4f}")
        if kn == kn and nxt == nxt:
            check(f"s{k} pair {m}: known end lies between the last D with both rings and the next stored D", Ds[-1] <= kn <= nxt, f"{Ds[-1]:g} <= {kn:g} <= {nxt:g}")
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.DictWriter(h, list(out[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(out)
    finish()


def cmd_flow():
    """the rings of a flow solution over a falling list of D, by continuation of the --seeds (D:X:P) and by wide nets at the D of --nets (D:n)"""
    import csv
    k = int(KW["solution"])
    dirs = KW["tables"].split(",")
    Ds = [float(v) for v in KW["Ds"].split(",")]

    def met(D):
        for d in dirs:
            p = os.path.join(d, f"s{k}_{D:g}_G1.npz")
            if os.path.exists(p):
                return p
        raise FileNotFoundError(f"no table of solution {k} at D {D:g} in {dirs}")

    seeds = [tuple(float(t) for t in v.split(":")) for v in KW.get("seeds", "").split(",") if v]       # D:X:P
    nets = {float(v.split(":")[0]): (int(v.split(":")[1]), 1e-4, 5000.0) for v in KW.get("nets", "").split(",") if v}
    rows = flow_follow(met, Ds, seeds, nets, log=lambda t: print(t, flush=True))
    out = [flow_row(k, r["D"], r, r["found_by"]) for r in rows]
    for D in Ds:
        here = [r for r in out if float(r["D"]) == D]
        print(f"D {D:g}: {len(here)} rings, index sum {index_sum(here)}")
    if "out" in KW:
        write_rows(KW["out"], out)
    finish()


def flow_row(k, D, r, how):
    return dict(solution=k, D=f"{D:.6f}", x=f"{r['X']:.10g}", y=f"{r['P']:.10g}", turns=f"{r['turns']:.8g}", trace=f"{r['trace']:.10g}", rotation=r["rotation"],
                kind=kind_of(r["trace"]), pair=int(math.floor(r["rotation"] + 1e-9)), found_by=how)


def write_rows(path, rows):
    import csv
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


NET_COLS = ["solution", "D", "n", "xlo", "xhi", "plo", "pmax", "starts", "rings", "pairs"]


def cmd_net():
    """every ring of the flow table TABLE.npz that a net of --n x --n starts finds (flow_net), to --out as ring_count.py's rows: net TABLE.npz --solution=K --D=D --n=300 [--xlo=1e-4 --xhi=0.99 --plo=1 --pmax=5000] [--summary=CSV appends one row: the net, its starts and its rings]"""
    import csv
    import flow_rings as FR
    k, D = int(KW["solution"]), float(KW["D"])
    found = flow_net(FR.Metric(ARGS[1]), int(KW.get("n", 300)), float(KW.get("xlo", 1e-4)), float(KW.get("pmax", 5000)), 5.0, 0.0, float(KW.get("xhi", 0.99)), float(KW.get("plo", 1.0)))
    rows = [flow_row(k, D, r, "net") for r in sorted(found, key=lambda r: r["X"])]
    print(f"D {D:g}: {len(rows)} rings, index sum {index_sum(rows)}")
    if "out" in KW:
        write_rows(KW["out"], rows)
    if "summary" in KW:
        new = not os.path.exists(KW["summary"])
        with open(KW["summary"], "a", newline="") as h:
            w = csv.DictWriter(h, NET_COLS, lineterminator="\n")
            if new:
                w.writeheader()
            w.writerow(dict(solution=k, D=f"{D:g}", n=int(KW.get("n", 300)), xlo=KW.get("xlo", "1e-4"), xhi=KW.get("xhi", "0.99"), plo=KW.get("plo", "1"), pmax=KW.get("pmax", "5000"),
                            starts=flow_net.starts, rings=len(rows), pairs=" ".join(sorted({f"{r['pair']}:{r['kind']}" for r in rows}))))
    finish()


def cmd_merge():
    """the rows of several ring_count.py tables in one, a ring of the same D, x and y once (the first), sorted by D and x, with the rings and index sum per D: merge A.csv B.csv ... --out=CSV"""
    import csv
    rows = []
    for p in ARGS[1:]:
        for r in csv.DictReader(open(p)):
            if not any(r["solution"] == q["solution"] and abs(float(r["D"]) - float(q["D"])) < 1e-9 and abs(float(r["x"]) / float(q["x"]) - 1) < 1e-5
                       and abs(float(r["y"]) / float(q["y"]) - 1) < 1e-5 for q in rows):
                rows.append(r)
    rows.sort(key=lambda r: (int(r["solution"]), float(r["D"]), float(r["x"])))
    for k, D in sorted({(int(r["solution"]), float(r["D"])) for r in rows}):
        here = [r for r in rows if int(r["solution"]) == k and float(r["D"]) == D]
        pairs = {}
        for r in here:
            pairs[r["pair"]] = pairs.get(r["pair"], 0) + 1
        print(f"solution {k} D {D:g}: {len(here)} rings, index sum {index_sum(here)}, pairs " + " ".join(f"{m}:{c}" for m, c in sorted(pairs.items())))
    if "out" in KW:
        write_rows(KW["out"], rows)
    finish()


def read_all(path):
    import csv
    return [dict(r, D=float(r["D"]), x=float(r["x"]), y=float(r["y"]), trace=float(r["trace"]), rotation=float(r["rotation"]), pair=int(r["pair"]), solution=int(r["solution"]))
            for r in csv.DictReader(open(path))]


def reference_ends():
    """{(solution, pair): (D, file)} of the ends already in the repository: core_rings_ends.csv (solutions 1 to 4, every pair), flow_ends.csv (solution 5)"""
    import csv
    out = {}
    for r in csv.DictReader(open(os.path.join(HERE, "core_rings_ends.csv"))):
        if int(r["solution"]) == 4:
            out[(4, int(r["pair"]))] = (float(r["D"]), "core_rings_ends.csv")
    for r in csv.DictReader(open(os.path.join(HERE, "flow_ends.csv"))):
        if int(r["solution"]) == 5:
            out[(5, {"last": 0, "second": 1}[r["pair"]])] = (float(r["end"]), "flow_ends.csv")
    return out


ENDS_COLS = ["solution", "pair", "D_both_last", "D_without", "fold_order1", "fold_order2", "fold_order3", "fold_spread", "partner_zero", "reference_D", "reference_from",
             "reference_in_bracket", "end_D", "end_from"]


def ends_table(rows):
    """one row per pair: the last stored D that holds both its rings, the next stored D above it at which the census has no ring of the pair, the zero of the squared
    separation by order 1, 2, 3, the zero of (rotation - m)^2 of an elliptic partner, and the end taken"""
    ref = reference_ends()
    if MUT == "reference":
        ref = {k: (d + 0.2, f) for k, (d, f) in ref.items()}
    found = pair_of([dict(r, turns=0.0) for r in rows])
    out = []
    for (k, m), byD in sorted(found.items()):
        Ds = sorted(byD)
        alls = sorted({r["D"] for r in rows if r["solution"] == k})
        nxt = next((d for d in alls if d > Ds[-1] + 1e-9 and not any(r["solution"] == k and r["pair"] == m and r["D"] == d for r in rows)), float("nan"))
        fs = [sep2(*byD[D], False) for D in Ds]
        fold = {o: zero_beyond(Ds, fs, o) for o in (1, 2, 3) if len(Ds) > o}
        vals = [v for v in fold.values() if v == v]
        ell = sorted((r["D"], (r["rotation"] - m) ** 2) for r in rows if r["solution"] == k and r["pair"] == m and r["kind"] == "stable" and m < r["rotation"] < m + 0.5)
        pz = zero_beyond([d for d, _ in ell], [v for _, v in ell], 1) if len(ell) >= 2 else float("nan")
        rd, rf = ref.get((k, m), (float("nan"), ""))
        inside = "" if rd != rd or nxt != nxt else ("yes" if Ds[-1] <= rd <= nxt else "no")
        if rd == rd and inside != "no":
            end, how = rd, rf
        elif vals:
            end, how = sum(vals) / len(vals), "fold, mean over order"
        else:
            end, how = float("nan"), "bracket only"
        out.append(dict(solution=k, pair=m, D_both_last=Ds[-1], D_without=nxt, fold_order1=fold.get(1, float("nan")), fold_order2=fold.get(2, float("nan")), fold_order3=fold.get(3, float("nan")),
                        fold_spread=(max(vals) - min(vals)) if vals else float("nan"), partner_zero=pz, reference_D=rd, reference_from=rf, reference_in_bracket=inside, end_D=end, end_from=how))
    return out


def cmd_ends():
    """the table of ends: ends --rings=ring_count_rings.csv --out=ring_count_ends.csv [--mutate=drop|reference]"""
    import csv
    rows = read_all(KW["rings"])
    if MUT == "drop":
        rows = [r for r in rows if not (r["solution"] == 5 and abs(r["D"] - 3.6) < 1e-6 and r["pair"] == 1 and r["kind"] == "ray")]
    for k, D in sorted({(r["solution"], r["D"]) for r in rows}):
        s = index_sum([r for r in rows if r["solution"] == k and r["D"] == D])
        check(f"solution {k} D {D:g}: the sum of sign(2 - trace) over the rings is 0", s == 0, f"index sum {s}")
    tab = ends_table(rows)
    for e in tab:
        if e["solution"] == 4 and e["reference_D"] == e["reference_D"] and e["D_without"] == e["D_without"]:
            check(f"solution 4 pair {e['pair']}: the end of core_rings_ends.csv lies between the last D with both rings and the next D without", e["reference_in_bracket"] == "yes",
                  f"{e['D_both_last']:g} <= {e['reference_D']:g} <= {e['D_without']:g}")
    print("solution pair  both-ring D up to  without  fold o1  o2  o3   spread   partner  reference  in bracket  end")
    for e in tab:
        f = lambda v: "   -   " if v != v else f"{v:.4f}"
        print(f"{e['solution']:>5} {e['pair']:>4}  {e['D_both_last']:>10g} {f(e['D_without']):>9} {f(e['fold_order1'])} {f(e['fold_order2'])} {f(e['fold_order3'])} {f(e['fold_spread'])} {f(e['partner_zero'])} "
              f"{f(e['reference_D'])} {e['reference_in_bracket'] or '-':>4}  {f(e['end_D'])}  ({e['end_from']})")
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.DictWriter(h, ENDS_COLS, lineterminator="\n")
            w.writeheader()
            for e in tab:
                w.writerow({c: (f"{v:.6g}" if isinstance(v, float) and v == v else ("" if isinstance(v, float) else v)) for c, v in e.items()})
    finish()


def svg_text():
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
    import data_graphs as G
    import csv

    rows = read_all(os.path.join(HERE, "ring_count_rings.csv"))
    ends = list(csv.DictReader(open(os.path.join(HERE, "ring_count_ends.csv"))))
    if MUT == "shift":
        ends = [dict(e, end_D=str(float(e["end_D"]) + 0.1) if e["end_D"] else "") for e in ends]
    svg = G.Svg(1000)
    y = G.caption(svg, 16, 26, "Pairs of light rings of solutions 4 and 5: how often light swings about each ring in half a period",
                  "One point per closed ray at a stored D: the unstable ray of pair m at height m, the pair's other ring at m + 1/2 or between. A cross marks the end of a pair.")
    shape = {"ray": "circle", "negative": "square", "stable": "diamond"}
    top = y
    for k, ylab in ((4, "solution 4"), (5, "solution 5")):
        X, Y = G.axes(svg, 100, top + 6, 840, 230, (3.1, 4.0), (-0.4, 4.4), "D", f"rotation number, {ylab}", xfmt=lambda v: f"{v:.2f}".rstrip("0").rstrip("."), yfmt=lambda v: f"{v:g}" if abs(v - round(v)) < 1e-9 else "")
        for r in rows:
            if r["solution"] != k:
                continue
            m = r["pair"]
            G.marker(svg, shape[r["kind"]], X(r["D"]), Y(r["rotation"]), G.SERIES[m], f"solution {k}, D {r['D']:g}, pair {m}, {r['kind']} ring: rotation {r['rotation']:.4g}, trace {r['trace']:.6g}")
        for e in ends:
            if int(e["solution"]) != k:
                continue
            m = int(e["pair"])
            if e["end_D"]:
                G.marker(svg, "cross", X(float(e["end_D"])), Y(m), G.INK, f"solution {k} pair {m} ends at D {float(e['end_D']):.5g} ({e['end_from']})")
            else:
                svg.line(X(float(e["D_both_last"])), Y(m), X(float(e["D_without"])), Y(m), G.INK, 3)
                svg.add(f'<title>solution {k} pair {m} ends between D {e["D_both_last"]} and {e["D_without"]}</title>')
        G.legend(svg, 940, top - 4, [(f"pair {m}", G.SERIES[m]) for m in range(4 if k == 4 else 3)])
        top += 290
    h = G.footnote(svg, ["ring_count.py; ring_count_rings.csv and ring_count_ends.csv of solver/newmath"], None,
                   ["circle: unstable ray, square: the other ring when unstable, diamond: stable ring; a bar is an end known only to lie between two stored D (solution 5, pair 2)"],
                   top, "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(h)


def cmd_svg():
    """the figure ring_count.svg from the two tables: svg [--check] [--mutate=shift]; also prints the points behind it"""
    text = svg_text()
    path = os.path.join(HERE, "ring_count.svg")
    rows = read_all(os.path.join(HERE, "ring_count_rings.csv"))
    print("solution  D  rings by pair (ray/other)")
    for k in (4, 5):
        for D in sorted({r["D"] for r in rows if r["solution"] == k}):
            here = [r for r in rows if r["solution"] == k and r["D"] == D]
            print(f"{k:>5} {D:6g}  " + " ".join(f"{m}:{sum(1 for r in here if r['pair'] == m)}" for m in sorted({r['pair'] for r in here})))
    if "check" in KW:
        same = os.path.exists(path) and open(path, encoding="utf-8").read() == text
        check("ring_count.svg is current", same)
        finish()
        return
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    print("wrote", path)
    finish()


def cmd_table():
    """markdown table of every ring at the given D with its turns and trace: table --rings=CSV --solution=K --Ds=D,D"""
    rows = read_all(KW["rings"])
    print("| D | pair | ring | turns | trace | rotation number | found by |")
    print("|---|---|---|---|---|---|---|")
    for D in [float(v) for v in KW["Ds"].split(",")]:
        here = sorted((r for r in rows if r["solution"] == int(KW["solution"]) and abs(r["D"] - D) < 1e-9), key=lambda r: (-r["pair"], r["x"]))
        if not here:
            print(f"| {D:g} | none stored | | | | | |")
        for r in here:
            print(f"| {D:g} | {r['pair']} | {r['kind']} | {float(r['turns']):.5f} | {r['trace']:.6g} | {r['rotation']:.5g} | {r['found_by']} |")
    finish()


def lagrange(x, xs, ys):
    """the polynomial through the points (xs, ys), exactly, at x"""
    return sum(y * np.prod([(x - xs[j]) / (xs[i] - xs[j]) for j in range(len(xs)) if j != i]) for i, y in enumerate(ys))


def predict_next(Ds, ns, ends, m, npts):
    """the D at which a further pair m appears, from the n of the averaged ring at the known ends: n - m at the end of pair m is taken as the quadratic (three known
    ends) or the straight line (two) in m through the n - m of the ends before it; n(D) is the polynomial through the npts stored D nearest the target side"""
    dl = {j: lagrange(ends[j], *[list(v) for v in zip(*sorted(zip(Ds, ns), key=lambda t: abs(t[0] - ends[j]))[:4])]) - j for j in ends if j < m}
    use = [m - 3, m - 2, m - 1] if npts == 3 else [m - 2, m - 1]
    use = [j for j in use if j in dl]
    target = m + lagrange(m, [float(j) for j in use], [dl[j] for j in use])
    lo = sorted(zip(Ds, ns))[:npts + 1]
    xs, ys = [t[0] for t in lo], [t[1] for t in lo]
    a, b = xs[0] - 0.5, xs[-1]
    for _ in range(80):
        c = (a + b) / 2
        if lagrange(c, xs, ys) > target:
            a = c
        else:
            b = c
    return target, (a + b) / 2



def cmd_swings():
    """n of the averaged ring (its swings per half echo, ring_resonance.py's Hamiltonian average) of solution 4 at each stored D: swings --bg=DIR [--out=CSV] (DIR holds the
    state samples of ring_resonance.py sample); a pair m can only be born where n - m is the small number of ring_resonance.py further"""
    import csv
    sys.argv = [sys.argv[0], "curve", "--bg=" + KW["bg"]]
    import ring_resonance as RR
    sol = RR.Solution(4, KW["bg"])
    out = []
    for D in sorted(float(d) for d in sol.D):
        mu, G = sol.at(D)
        for fam in ("ham", "inv2"):
            r = RR.center(RR.Ham(mu, G, fam))
            out.append(dict(solution=4, D=f"{D:g}", average=fam, n=f"{r['omega']:.6f}" if r else "", x=f"{r['x']:.6f}" if r else ""))
    print("D    n (ham)   n (inv2)")
    for D in sorted({o["D"] for o in out}, key=float):
        a = {o["average"]: o["n"] for o in out if o["D"] == D}
        print(f"{D:>6} {a['ham']:>9} {a['inv2']:>9}")
    check("n falls as D rises at every stored D (monotone)", all(float(a["n"]) > float(b["n"]) for a, b in zip([o for o in out if o["average"] == "ham"], [o for o in out if o["average"] == "ham"][1:])) if MUT != "order" else False)
    Ds = sorted({float(o["D"]) for o in out})
    ns = [float(next(o["n"] for o in out if float(o["D"]) == D and o["average"] == "ham")) for D in Ds]
    ends = {int(r["pair"]): float(r["end_D"]) for r in csv.DictReader(open(os.path.join(HERE, "ring_count_ends.csv"))) if r["solution"] == "4" and r["end_D"]}
    print("pair m  end D    n - m at the end (n by the cubic through the four nearest stored D)")
    for j in sorted(ends):
        near = sorted(zip(Ds, ns), key=lambda t: abs(t[0] - ends[j]))[:4]
        print(f"{j:>6} {ends[j]:8.4f}  {lagrange(ends[j], [t[0] for t in near], [t[1] for t in near]) - j:.4f}")
    print("pair m  from         target n - m  D of the birth")
    for m, npts in ((3, 2), (3, 3), (4, 2), (4, 3)):
        t, Dm = predict_next(Ds, ns, {j: ends[j] for j in ends if j < m}, m, npts + 1)
        print(f"{m:>6}  {'2 ends' if npts == 2 else '3 ends'}  {t - m:12.4f}  {Dm:.4f}" + (f"   (known end {ends[m]:.4f})" if m in ends else "   (below the stored D: n(D) extrapolated)"))
        out.append(dict(solution=4, D=f"{Dm:.4f}", average=f"birth_m{m}_{npts}ends", n=f"{t:.6f}", x=""))
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.DictWriter(h, ["solution", "D", "average", "n", "x"], lineterminator="\n")
            w.writeheader()
            w.writerows(out)
    finish()


def main():
    cmd = ARGS[0] if ARGS else ""
    {"selftest": selftest, "rt": cmd_rt, "fold": cmd_fold, "flow": cmd_flow, "net": cmd_net, "merge": cmd_merge, "ends": cmd_ends, "table": cmd_table, "swings": cmd_swings, "svg": cmd_svg}.get(cmd, lambda: print(__doc__) or sys.exit(2))()


if __name__ == "__main__":
    main()
