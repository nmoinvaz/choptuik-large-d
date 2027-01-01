#!/usr/bin/env python3
"""nk_box_numbers.py: the numbers of the four box certificates (proof/A_all.md section 7) that lean/tools/gen_nk_box_numbers.py reads, from the stored runs,
without running the boxes again (#1329, #361).

    nk_box_numbers.py box n POLYDIR SAMPLEDIR data/nk_box_numbers<n>.json --raw=nodes<n>.npz [--keep=DIR] [--nodes=0,1] [--code=DIR] [--mutate=rho|te]
    nk_box_numbers.py check data SAMPLES1 [SAMPLES2 ...] [--boxes=4,5] [--raw=RAWDIR] [--mutate=nearest]
    nk_box_numbers.py extra POLY1 POLY2 POLY3 POLY4 POLY5 CENTER.json data/nk_box_extra.json [--check [--mutate=down]]
    nk_box_numbers.py extra --pair=45 POLY4 POLY5 data/nk_box_extra.json [--check [--mutate=down]]

box: every node is nk_box.py's own Box.sample, with the columns of 1 - X'F' left out of nk_point.py's bounds (Matrices without its sweep), so the fields, the
norms n, k, q, TE and tE are formed by the run's code. POLYDIR holds poly.json and, when the run's inverse is stored, X.npy; SAMPLEDIR holds the run's
s<N>_<i>.npz. own, R, tV, tF, high, wide, n and the ellipse's B are copied from the samples; q, k, TE and tE are not stored there and are the recomputed ones.
Controls, at every node: n, w0 and e equal the stored ones bit for bit. With X.npy also XA, R, tV, tF (tV and tF are formed from TE, tE, q and k) and B.
Without X.npy the rounding terms of tV and tF, 20 K 2.3e-16 |X'| (2 + |op|) and the same times |inblock|, cannot be formed, but |X'| is one number for the
whole box: it is taken from the node where the rounding term is the largest share of the stored tF, and then, with the stored XA, tF and tV of every node must be the
stored ones within 1e-11 + 2e-15/(that share). With X.npy the same figures are printed beside the true |X'|. Exit 1 if a control fails, and no file is written.
--code=DIR: the samples' seal from the programs in DIR, poly.json and X.npy. --keep=DIR: each node's row is kept there and a later run with the same node
code reads it.
--mutate=rho runs another weight and --mutate=te moves the recomputed tail term of tF by 1e-6; both must exit 1.
--samples-on=PLATFORM: the samples were made on another kind of machine, whose float64 sums may differ from this one's in the last bits (box 4: Windows
AMD64). The bit for bit control of the norms is then nk_box_norms.py on that platform, and --checked-there=5,25 names the nodes it has passed there. A node
whose n differs here by at most 1e-13 of it is not a failure; every other control stays as it is. The json's "control" lists the nodes bit equal here, the
differences, the nodes passed there and those not yet run there. Each platform's norms carry nk_point.py's factor 1 + 1e-9, far above the difference.
Time: nk_fixed.py's norm of a field is kept on the field and its integers are converted with map; the controls show that the bits are the run's.
check: one SAMPLES folder each for the boxes from 1 on, or for the boxes --boxes names (--boxes=4,5: the folders of boxes 4 and 5). Every number of nk_box_numbers<n>.json that is in a sample is at least the sample's (all are upper bounds); q against the stored n; k, TE and tE against
the floats that box wrote to RAWDIR/nodes<n>.npz (left out for a box without that file). Exit 1 if one is below. --mutate=nearest rounds the json's numbers to 12 digits to nearest and must exit 1.
extra: the Y parts of the center distances at the shared ends (yDist) and the distance of the D = infinity record's center from box 1's center at e = 0
(recDist), in ball arithmetic, the upper end rounded up. CENTER.json holds the certified center rounded to float64, so recDist carries 2^-52 |Y| for that.
With the check flag nothing is written, and the exit code is 1 if a stored number is below; --mutate=down rounds the stored ones down to 6 digits and must exit 1.
--pair=45 makes only that pair's number, from the poly.json folders of its two boxes, and adds it to the json without touching the other numbers (the polys of boxes 1 to 3
are on macmini-m5-pro); with the check flag it checks only that pair.

Folders: poly.json of boxes 1 and 2 is I361-modebox-mm5/first/poly_box1.json.xz and I361-joins-mm5/poly_box2.json.xz of the raw-data repository
(git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw), box 4's poly.json and samples are
I361-box4-win2/box4_join_inputs.tar.xz, CENTER.json is I361-modes/infinity/CENTER.json. The samples of boxes 1 to 3 and box 3's poly.json and X.npy are in
the run folders on macmini-m5-pro."""
import hashlib
import inspect
import json
import os
import platform
import sys
import time
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction
from types import SimpleNamespace

import numpy as np

ARGS = sys.argv[1:]
sys.argv = sys.argv[:1]                      # nk_point.py reads its options from argv when it is imported

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))          # also under python -I
from flint import acb, arb, ctx              # noqa: E402

import nk_box                                # noqa: E402
import nk_fixed                              # noqa: E402
import nk_point                              # noqa: E402
from nk_fixed import top, up                 # noqa: E402

PREC = ctx.prec
OPT = dict(v[2:].split("=", 1) for v in ARGS if v.startswith("--") and "=" in v)
FLAGS = {v for v in ARGS if v.startswith("--") and "=" not in v}
POS = [v for v in ARGS if not v.startswith("--")]
NAMES = ("Y", "c", "W", "Z", "G", "E", "P", "Y1", "Z1", "R1")
STORED = ("own", "R", "tV", "tF", "high", "wide")
RUN = dict(rho="41/1024", Jc="130", Mc="71")
BOXES = {1: dict(a="0", b="1/2000", K=12, J=60, M=31, N=25, kw=dict(RUN, M2="101")),
         2: dict(a="1/2000", b="13/10000", K=9, J=60, M=31, N=25, kw=dict(RUN, M2="101")),
         3: dict(a="13/10000", b="21/6250", K=10, J=66, M=31, N=61, kw=dict(RUN, M2="121", dN="110")),
         4: dict(a="21/6250", b="1/198", K=12, J=76, M=31, N=55, kw=dict(RUN, M2="131", dN="170", d1="28")),
         5: dict(a="1/198", b="1/173", K=10, J=76, M=31, N=61, kw=dict(RUN, M2="161", dN="170", d1="28"))}
PAIRS = ("12", "23", "34", "45")
CAUGHT, HERE = {}, {}


def moduli(a, b):
    """nk_fixed.moduli with map for the generator: the same conversions, quicker"""
    return np.hypot(np.fromiter(map(int, a), float, len(a)), np.fromiter(map(int, b), float, len(b))) * nk_fixed.ULP


def norm(s):
    """nk_fixed.Fld.norm, the sum of the moduli kept on the field (re and im never change; e does, so it is added each time)"""
    if not hasattr(s, "kept"):
        def floats(p):
            c, v = p.coeffs(), np.zeros((s.N + 1) * s.S)
            v[:len(c)] = np.fromiter(map(int, c), float, len(c))
            return v
        s.kept = nk_fixed.total(np.hypot(floats(s.re), floats(s.im)) * nk_fixed.ULP)
    return s.kept + s.e


nk_fixed.moduli, nk_fixed.Fld.norm = moduli, norm


class Columnless(nk_point.Matrices):
    """nk_point.Matrices without its columns: the float fields, their errors and |A|, which is all that Norms and XA read"""
    def sweep(s, put): pass


def bounds(s, X=None, near=None):
    """the part of nk_point.Point.bounds that sample's norms, TE and tE need; R and XA only where the run's X is stored"""
    st, J, M, Jc, Mc, L, n = s.st, s.J, s.M, s.Jc, s.Mc, s.L, s.n
    st.derivative_fields()
    out = up(sum((abs(v) for j, p in enumerate(s.r) for i, v in enumerate(p) if j > Jc or abs(i - L) > Mc), arb(0))
             + sum((abs(v) for j, p in enumerate(s.big) for i, v in enumerate(p) if j > J or abs(i - Mc) > M), arb(0)))
    mt = s.mt = Columnless(st, J, s.M2, s.Lm, s.N1, s.tol)
    s.exact = nk_point.Exact(st)
    w0, e0 = mt.w0, mt.e0
    Amax = 1 / np.sqrt(1 + (w0 * 0.999999) ** 2) + e0
    R, XA = np.nan, Amax
    if HERE["X"]:
        col = np.abs(X).sum(0) * (1 + 1e-10)
        Xn = top(1.0, col.max())
        R = float((col[:n] * np.array([up(abs(z)) for z in s.inblock()])).sum()) * 1.001 + out + st.AG.e * Xn
        inb = (mt.jr <= J) & (abs(mt.mr) <= M)
        wt = np.ones(len(mt.jr))
        wt[inb] = col[:n]
        XA = top(Amax, (wt * mt.ar).max()) * (1 + 1e-12)
    far = nk_point.Norms(mt, extra=True, near=near)
    return dict(R=R, XA=XA, w0=w0, e0=e0, far=far, z=np.zeros(1), zw=0.0, high=0.0, wide=0.0, sgf=[0.0], sigf=[SimpleNamespace(q=0.0, op=0.0)])


class Numpy:
    """numpy as nk_box.py sees it here: sample's savez writes nothing and hands over its arrays and locals; a missing X.npy reads as zeros"""
    def __getattr__(s, name): return getattr(np, name)

    def load(s, name, *a, **k):
        if str(name).endswith("/X.npy") and not HERE["X"]: return np.zeros((HERE["K"], 1, 1))
        return np.load(name, *a, **k)

    def savez(s, name, **res):
        f = sys._getframe(1).f_locals
        CAUGHT.update(res=res, **{v: f[v] for v in ("k", "q", "TE", "tE", "f", "dd", "dG", "d0", "dc", "dW", "ds", "src", "rf", "o", "s", "p", "far")})


def box_of(n, folder, with_x=True):
    b = BOXES[n]
    ctx.prec = PREC
    nk_point.kw.clear()
    nk_point.kw.update(b["kw"])
    HERE.update(K=b["K"], X=with_x and os.path.exists(f"{folder}/X.npy"))
    nk_box.np = Numpy()
    return nk_box.Box(Fraction(b["a"]), Fraction(b["b"]), b["K"], folder, b["J"], b["M"]), b


def exact(x):
    """the double x as a decimal, every digit of it"""
    return str(Decimal(float(x)))


def seal(folder, code, kw):
    h = hashlib.sha256(repr(sorted(kw.items())).encode())
    for f in (f"{folder}/poly.json", f"{folder}/X.npy", *(f"{code}/{v}" for v in ("nk_box.py", "nk_point.py", "nk_fixed.py"))):
        with open(f, "rb") as g:
            while part := g.read(1 << 24): h.update(part)
    return h.hexdigest()[:16]


def ellipses(stored, B, N):
    """nk_box.py join's choice of the ellipse and the degree for the near columns and for X'F, and the Z and R it gets"""
    def between(most, tau, col):
        best = (np.inf,)
        for v, b in zip(nk_box.ELL, B):
            for d in range(1, N):
                eps = 2 * b[col] * v ** -float(d) / (v - 1); cos = np.cos(np.pi * d / (2 * N)) - d * N * 2 ** -30
                val = (most + tau + eps) / cos + eps + tau if cos > 0 else np.inf
                best = min(best, (val, v, d, eps, 1 / cos))
        return best
    get = lambda k: top(*[float(v[k]) for v in stored])
    nz, nr = between(get("own"), get("tV"), 0), between(get("R"), get("tF"), 1)
    Z, R = top(nz[0], get("high"), get("wide")) * (1 + 1e-9), nr[0] * (1 + 1e-9)
    out = {key: {"rho": exact(v[1]), "d": v[2], "B": exact(B[nk_box.ELL.index(v[1])][col])} for key, v, col in (("Z", nz, 0), ("R", nr, 1))}
    return out, f"{Z:.4f}", f"{R:.2e}"


def node_row(s, n, i, v, hasx, tag, mutate):
    """sample's numbers at node i against the stored sample v: the row for the json and what the controls found"""
    N = BOXES[n]["N"]
    CAUGHT.clear()
    ctx.prec = PREC
    s.sample(N, i)
    c, res = CAUGHT, CAUGHT["res"]
    bad = []
    if v["box"].tolist()[:6] != tag or int(v["N"]) != N or int(v["i"]) != i: bad.append(f"node {i}: the sample is of another box")
    for key in ("n", "w0", "e") + (("XA", "R", "tV", "tF") if hasx else ()) + (("B",) if hasx and "B" in v else ()):
        if not np.array_equal(res[key], v[key]): bad.append(f"node {i}: {key} differs from the stored one by {np.max(np.abs(res[key] / v[key] - 1)):.1e} of it")
    f, o, XA = c["f"], c["o"], float(v["XA"])
    dG = c["dG"] * (1 + 1e-6 if mutate == "te" else 1)
    main_v = 1.01 * XA * (c["rf"] * f["G"] * c["dd"] / 2 + dG * c["rf"] * c["d0"] / 2 + c["dc"] * (f["W"] * c["d0"] / 2 + c["src"])
                          + f["c"] * (c["dW"] * c["d0"] / 2 + f["W"] * c["dd"] / 2 + c["ds"]) + dG * c["k"] / o["w0"])
    main_f = 1.01 * XA * dG
    parts = dict(main_v=float(main_v), main_f=float(main_f), tV=float(v["tV"]), tF=float(v["tF"]), op=float(c["far"].op),
                 block=up(sum((abs(z) for z in c["p"].inblock()), arb(0))), nX=float(s.nX.sum()) if hasx else None)
    n_ = dict(zip(NAMES, map(float, v["n"])))
    if float(c["q"]) != n_["Z1"] * n_["W"] / 2 + n_["R1"]: bad.append(f"node {i}: q is not the q of the stored norms")
    row = dict(i=i, **{k: exact(v[k]) for k in STORED}, **{k: exact(c[k]) for k in ("q", "k", "TE", "tE")}, n={k: exact(x) for k, x in n_.items()})
    return dict(row=row, bad=bad, n=float(np.abs(res["n"] / v["n"] - 1).max()), parts=parts,
                said=f"q {c['q']:.4f}, k {c['k']:.6f}, TE {c['TE']:.2e}, tE {c['tE']:.2e}")


def rounding(done, K):
    """|X'| from the node whose stored tF has the largest rounding term, and how far tF and tV of every node then are from the stored ones"""
    c = 20 * K * 2.3e-16
    parts = [d["parts"] for d in done]
    share = lambda v: 1 - v["main_f"] / v["tF"]
    star = max(parts, key=share)
    nX = (star["tF"] - star["main_f"]) / (c * star["block"])
    off_f = max(abs((v["main_f"] + c * nX * v["block"]) / v["tF"] - 1) for v in parts)
    off_v = max(abs((v["main_v"] + c * nX * (2 + v["op"])) / v["tV"] - 1) for v in parts)
    tol = 1e-11 + 2e-15 / share(star) if share(star) > 0 else 0.0
    lines = (f"rounding term: share of the stored tF {min(map(share, parts)):.2e} to {share(star):.2e}, |X'| {nX:.10e}; tF of every node within {off_f:.2e}, "
             f"tV within {off_v:.2e}, tolerance {tol:.2e}")
    if parts[0]["nX"] is not None: lines += f"; |X'| over the true one minus 1: {nX / parts[0]['nX'] - 1:.2e}"
    return lines, nX > 0 and off_f <= tol and off_v <= tol


def box(n, poly, samples, out):
    t0 = time.time()
    s, b = box_of(n, poly)
    mutate = OPT.get("mutate")
    if mutate == "rho": s.fr = Fraction(41, 1023)
    N, hasx = b["N"], HERE["X"]
    nodes = [int(v) for v in OPT["nodes"].split(",")] if "nodes" in OPT else list(range(N))
    nk_point.Point.bounds = bounds
    if not hasx:
        nk_box.Box.ellipse = lambda *a: (np.nan, np.nan)
        nk_box.Box.tag = lambda b: [str(v) for v in (b.a, b.b, b.K, b.J, b.M, b.fr)] + ["no X.npy"]           # the run's seal hashes X.npy
    tag = [str(s.a), str(s.b), str(s.K), str(s.J), str(s.M), "41/1024"]
    stored = [dict(np.load(f"{samples}/s{N}_{i}.npz")) for i in range(N)]
    me = hashlib.sha256((repr(BOXES[n]) + "".join(inspect.getsource(v) for v in (moduli, norm, Columnless, bounds, Numpy, box_of, node_row))).encode()).hexdigest()[:16]
    keep = OPT.get("keep") if not mutate else None
    there, passed = OPT.get("samples-on"), {int(v) for v in OPT.get("checked-there", "").split(",") if v}
    done = []
    print(f"box {n}: {len(nodes)} of {N} nodes, X.npy {'used' if hasx else 'not stored'}, node code {me}", flush=True)
    for i in nodes:
        t1, c1, path = time.time(), time.process_time(), keep and f"{keep}/box{n}_{i}.json"
        d = json.load(open(path)) if path and os.path.exists(path) else None
        if d is None or d.get("code") != me or (d["bad"] and not there):
            d = dict(node_row(s, n, i, stored[i], hasx, tag, mutate), code=me)
            d.update(wall=time.time() - t1, cpu=time.process_time() - c1)
            if path:
                with open(path + ".part", "w") as g: json.dump(d, g)
                os.replace(path + ".part", path)
        done.append(d)
        print(f"node {i}: {d['wall']:.1f} s ({d['cpu']:.1f} s of CPU); {d['said']}; bad so far {sum(len(v['bad']) for v in done)}", flush=True)
    bad = [line for d in done for line in d["bad"]]
    rows = [d["row"] for d in done]
    control = None
    if there:
        differ = {i: d["n"] for i, d in zip(nodes, done) if d["n"]}
        excused = tuple(f"node {i}: {what} " for i, v in differ.items() if v <= 1e-13 for what in ("n differs", "q is not"))
        bad = [line for line in bad if not line.startswith(excused)]
        for r in rows:          # q of the stored norms: float64 products and a sum, the same bits on every platform
            m = {k: float(v) for k, v in r["n"].items()}
            r["q"] = exact(m["Z1"] * m["W"] / 2 + m["R1"])
        control = dict(samples_on=there, compared_on=f"{platform.system()} {platform.machine()}", bit_equal_here=[i for i in nodes if i not in differ],
                       differ_here={str(i): f"{v:.1e}" for i, v in differ.items()}, bit_equal_there=sorted(passed), not_run_there=[i for i in differ if i not in passed])
        print(f"control: {len(control['bit_equal_here'])} nodes bit equal here, {len(differ)} differ here, of which not run on {there}: {control['not_run_there']}")
    if "code" in OPT and hasx:
        want, got = stored[0]["box"][6], seal(poly, OPT["code"], b["kw"])
        print(f"seal of the samples {want}, of {OPT['code']}, poly.json and X.npy {got}")
        if want != got: bad.append("the seal differs")
    ell = None
    if len(nodes) == N:
        ell, Z, R = ellipses(stored, stored[(N - 1) // 2]["B"], N)
        rec = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", f"nk_box{n}.json")))
        print(f"join of the stored samples: Z {Z} (record {rec['Z']}), R {R} (record {rec['R']}); ellipses Z {ell['Z']['rho']}, {ell['Z']['d']}; R {ell['R']['rho']}, {ell['R']['d']}")
        if (Z, R) != (rec["Z"], rec["R"]): bad.append("Z or R of the stored samples is not the record's")
    print(f"largest difference from the stored norms {max(d['n'] for d in done):.1e} (relative)")
    said, holds = rounding(done, s.K)
    print(said)
    if not holds and (not hasx or mutate == "te"): bad.append("tF and tV of the nodes do not come from one |X'|")
    wall, cpu = sum(d["wall"] for d in done), sum(d["cpu"] for d in done)
    print(f"{len(nodes)} nodes: {wall / len(nodes):.1f} s a node ({cpu / len(nodes):.1f} s of CPU); this run {time.time() - t0:.0f} s")
    for line in bad[:20]: print("FAIL:", line)
    if bad: print(f"FAIL: box {n}, {len(bad)} controls; no file written"); return 1
    if "raw" in OPT: np.savez(OPT["raw"], **{k: np.array([float(r[k]) for r in rows]) for k in ("q", "k", "TE", "tE")}, i=np.array([r["i"] for r in rows]))
    if ell:
        with open(out, "w") as g:
            json.dump(dict(format=1, box=n, rho=b["kw"]["rho"], e=[b["a"], b["b"]], N=N, nodes=rows, **ell, **(dict(control=control) if control else {})), g, indent=0)
            g.write("\n")
    print(f"PASS: box {n}, every control" + (f"; wrote {out}" if ell else "; no file (not every node)"))
    return 0


def rounded(x, digits, mode):
    with localcontext(prec=digits, rounding=mode):
        f = Fraction(x)
        return str(Decimal(f.numerator) / Decimal(f.denominator))


def check(data, samples):
    mutate = OPT.get("mutate")
    ids = [int(v) for v in OPT["boxes"].split(",")] if "boxes" in OPT else list(range(1, len(samples) + 1))
    assert len(ids) == len(samples) and set(ids) <= set(BOXES), "--boxes names one box for each SAMPLES folder"
    cut = (lambda x: f"{float(x):.12g}") if mutate == "nearest" else str
    total, below, unraw = 0, [], []
    for n, folder in zip(ids, samples):
        d = json.load(open(f"{data}/nk_box_numbers{n}.json"))
        has = "raw" in OPT and os.path.exists(f"{OPT['raw']}/nodes{n}.npz")
        raw = np.load(f"{OPT['raw']}/nodes{n}.npz") if has else None
        if not has: unraw.append(n)
        N = BOXES[n]["N"]
        assert d["N"] == N and [r["i"] for r in d["nodes"]] == list(range(N)), f"box {n}: nodes"
        assert raw is None or raw["i"].tolist() == list(range(N)), f"box {n}: nodes of the raw file"
        for r in d["nodes"]:
            i = r["i"]
            v = np.load(f"{folder}/s{N}_{i}.npz")
            m = dict(zip(NAMES, map(float, v["n"])))
            pairs = [(k, r[k], float(v[k])) for k in STORED] + [(f"n.{k}", r["n"][k], m[k]) for k in NAMES]
            pairs += [("q", r["q"], m["Z1"] * m["W"] / 2 + m["R1"])] + ([(k, r[k], float(raw[k][i])) for k in ("k", "TE", "tE")] if raw else [])
            if 2 * i == N - 1:
                pairs += [(f"{key}.B", d[key]["B"], float(v["B"][nk_box.ELL.index(float(d[key]["rho"]))][col])) for col, key in enumerate(("Z", "R"))]
            for name, said, has in pairs:
                total += 1
                if Fraction(cut(said)) < Fraction(has): below.append(f"box {n} node {i} {name}: {cut(said)} < {exact(has)}")
    for line in below[:5]: print("below:", line)
    print(f"{'FAIL' if below else 'PASS'}: {total} numbers, {len(below)} below their source" + (f"; k, TE and tE not compared for box{'es' if len(unraw) > 1 else ''} {', '.join(map(str, unraw))} (no nodes<n>.npz in --raw)" if unraw else ""))
    return 1 if below else 0


def fraction(x):
    """an arb's exact value"""
    man, exp = x.man_exp()
    return Fraction(int(man)) * Fraction(2) ** int(exp)


def center(n, folder, sign):
    """Y (as {(j, mu): acb}), w and the unsymmetrized Y of the center polynomial of box n at s = sign"""
    s, b = box_of(n, folder, with_x=False)
    kw = nk_point.kw                                 # the sizes of nk_point.Point, whose fields read does not need
    Jc, Mc = int(kw.get("Jc", s.J)), int(kw.get("Mc", s.M))
    p = SimpleNamespace(Jc=Jc, Mc=Mc, N=Jc + int(kw.get("dN", 30)), L=Mc + int(kw.get("dL", 44)))
    p.real = lambda Ya: nk_point.Point.real(p, Ya)
    s.read(p)
    o = json.load(open(f"{folder}/poly.json"))
    ctx.prec = 256
    Y, raw = {}, {}
    for k, rows in enumerate(s.Y):
        for j, row in enumerate(rows):
            for i, z in enumerate(row):
                if not (z.real == 0 and z.imag == 0): Y[j, i - Mc] = Y.get((j, i - Mc), acb(0)) + z * sign ** k
    for k, entries in enumerate(o["Y"]):
        for v in entries:
            z = acb(arb(v[2]) + (v[4] if len(v) > 4 else 0), arb(v[3]) + (v[5] if len(v) > 4 else 0))
            raw[v[0], v[1]] = raw.get((v[0], v[1]), acb(0)) + z * sign ** k
    w = sum((arb(v) * sign ** k for k, v in enumerate(o["w"])), arb(0))
    return Y, w, raw


def apart(a, b):
    return sum((abs(a.get(k, acb(0)) - b.get(k, acb(0))) for k in set(a) | set(b)), arb(0))


def pair(ends, ab):
    """the Y part of the distance of box a at its right end from box b at its left end, rounded up, and what the printed line says"""
    left, right = ends[int(ab[0]), 1], ends[int(ab[1]), -1]
    y = fraction(apart(left[0], right[0]).upper())
    print(f"yDist{ab}: {float(y):.6e} (the files' Y without the reflection {float(apart(left[2], right[2]).upper()):.6e}); |w| apart {float(abs(left[1] - right[1]).upper()):.3e}")
    return y


def extra(polys, centre, out, only=None):
    """polys: the poly.json folders of boxes 1 to 5; only: the pair ('45') whose number is made alone, from the folders of its two boxes"""
    y, rec = {}, None
    if only:
        a, b = int(only[0]), int(only[1])
        ends = {(a, 1): center(a, polys[0], 1), (b, -1): center(b, polys[1], -1)}
        ctx.prec = 256
        y[only] = pair(ends, only)
        values = dict(y)
    else:
        ends = {(n, sign): center(n, polys[n - 1], sign) for n, sign in ((1, -1), (1, 1), (2, -1), (2, 1), (3, -1), (3, 1), (4, -1), (4, 1), (5, -1))}
        ctx.prec = 256
        for ab in PAIRS: y[ab] = pair(ends, ab)
        o = json.load(open(centre))
        assert Fraction(o["rho"]) == Fraction(BOXES[1]["kw"]["rho"]), "the record's center has another weight"
        Y = {(j, m): acb(x, im) for j, m, x, im in o["Y"]}
        Y1, w1, _ = ends[1, -1]
        size = sum((abs(v) for v in Y.values()), arb(0))
        dy, dw, slack = apart(Y1, Y), abs(w1 - arb(o["omega"])), size * arb(2) ** -52 * arb("1.001") + arb("1e-30")
        rec = fraction((dy + dw + slack).upper())
        print(f"recDist: {float(rec):.6e} = |Y| {float(dy.upper()):.6e} + |w| {float(dw.upper()):.3e} + float64 rounding of CENTER.json {float(slack.upper()):.3e} (|Y| {float(size.upper()):.3f})")
        values = dict(y, rec=rec)
    if "--check" in FLAGS:
        d = json.load(open(out))
        said = dict(d["ydist"], rec=d["rec_vs_box1"])
        if OPT.get("mutate") == "down": said = {k: rounded(v, 6, ROUND_FLOOR) for k, v in said.items()}
        below = [k for k in values if k not in said or Fraction(said[k]) < values[k]]
        print(f"{'FAIL: below the recomputed distance: ' + ', '.join(below) if below else 'PASS: the stored distances are not below the recomputed ones'}")
        return 1 if below else 0
    if only:
        d = json.load(open(out))
        d["ydist"][only] = rounded(y[only], 20, ROUND_CEILING)
    else:
        d = dict(format=1, ydist={k: rounded(y[k], 20, ROUND_CEILING) for k in PAIRS}, rec_vs_box1=rounded(rec, 20, ROUND_CEILING))
    with open(out, "w") as g:
        json.dump(d, g, indent=0)
        g.write("\n")
    print("wrote", out)
    return 0


def main():
    if POS[:1] == ["box"] and len(POS) == 5: return box(int(POS[1]), *POS[2:])
    if POS[:1] == ["check"] and 3 <= len(POS) <= 7: return check(POS[1], POS[2:])
    if POS[:1] == ["extra"] and len(POS) == 8 and "pair" not in OPT: return extra(POS[1:6], *POS[6:])
    if POS[:1] == ["extra"] and len(POS) == 4 and "pair" in OPT: return extra(POS[1:3], None, POS[3], only=OPT["pair"])
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
