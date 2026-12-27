"""The growing modes `rtshoot modes` finds, as a table, and their check.

    python3 solver/rt/rt_shoot_modes.py add SOLUTION LOG ... [--csv=solver/rt/data/rt_modes.csv]
    python3 solver/rt/rt_shoot_modes.py boxes SOLUTION STATE LOG ... [--boxes=solver/rt/data/rt_boxes.csv]
    python3 solver/rt/rt_shoot_modes.py signs SOLUTION STATE LOG [--csv=...]
    python3 solver/rt/rt_shoot_modes.py states SOLUTION STATE ... [--csv=...]
    python3 solver/rt/rt_shoot_modes.py check [--csv=...] [--bar=1e-9] [--mutate=drop|basis|sign|ratio|ring]
    python3 solver/rt/rt_shoot_modes.py zeros STATE FILE [--im=-0.02,0.52] [--cut=1e-9] [--out=VECTORS]
    python3 solver/rt/rt_shoot_modes.py ring LOG [--count=N] [--mutate=zero]
    python3 solver/rt/rt_shoot_modes.py ring SOLUTION STATE LOG [--rings=solver/rt/data/rt_rings.csv]
    python3 solver/rt/rt_shoot_modes.py lift STATE VECTORS STATE2 OUT [--real=-0.05]
    python3 solver/rt/rt_shoot_modes.py kinds SOLUTION STATE VECTORS LOG [--csv=...] [--mutate=w]

add reads the logs of `rtshoot modes STATE --rates=...` (one state each, or several one after another) and puts a row
per zero of det M into the CSV; a row of the same solution, D, M and rate is replaced. rate is per unit of RT's t,
lambda = (4 pi / Delta) rate per unit of our tau, and gamma = 1 / lambda for a real one. residual is |M v| / (|M| |v|)
of the zero's vector, constraint its linearized constraint and angle the sine of its angle to the nearest gauge vector,
both relative; a row made by add has none of the three. The gauge vector of f = s^2 sits at a pole of det M (omega_3,
order 0), so its residual stays near 1e-6.

basis says how much a row proves. winding: a box of rt_boxes.csv at the same solution, D and M holds the rate and
closes, so these rows are all the zeros in that box. found: the zero is there, but nothing says that no other one is
near. sign: no zero, but the sign of det M at that real rate.

state_residual is how far the state itself misses RT's equations at that M, the largest mismatch of rt_shoot_check.py. A
state cut down from a larger M rather than solved misses by its cut harmonics (8e-4 at D 3.003 and M 32). kinds and
signs write it, and states fills it in for the rows of the same solution, D, M and mu.

boxes puts the winding boxes of the logs of `rtshoot modes STATE --box=...` into rt_boxes.csv, with the state's poles
inside (rt_shoot_poles.py). A box closes when its winding number is the table's zeros inside less the poles, and the
winding's sum is that of the zeros less that of the poles, to 0.005. Its ratio is the largest |det M / det M' - 1| on the
boundary, M' formed with a coarser plan of the steps: it compares two plans and bounds no error, but from 0.5 on the plan is too
coarse and the count says nothing. signs puts the values of a log of --scan=a,b,n into the table, under the same condition.

check, exit 1 when one fails: a gauge row's rate is mu, to the bar at the largest M and to 1e-6 below it; the first
solution's gamma at its largest M is hp/data/gamma_all.csv's, best row at that D, to that row's error or the bar,
whichever is larger; the rates of the largest two M of a mode agree to 1e-6; and a mode's constraint falls by half or
more from each M to the next. At one M its signed size can cross zero between two D, so it is compared with the largest at the
smaller M within 10% of D - 3. A zero that violates the constraint at both M is no mode and is not compared. Every box
closes, every row's basis is the one the boxes give, and every row has its state's residual. The signs change once at
each D and M, between the rates next to 0 (the gauge zero), and are the same at every D of one M: an odd number of real
zeros crossing a rate between two D would change one. An ellipse of rt_rings.csv counts the table's zeros and the gauge zeros 0
and mu inside it, conjugates too, less the state's poles. A log made with --mutate=coef must fail the second; --mutate=drop
takes a zero out of a closed box, basis calls a found row winding, sign turns one sign, ratio sets a box's to 0.6, and
ring adds 1 to an ellipse's count, and stays gives each mode the constraint it has at the next smaller M: each must fail.

zeros takes FILE of `rtshoot modes STATE --beyn=re,im,a,b,points,columns --out=FILE`, the columns M(rate)^-1 V on an ellipse, and
gives every zero of det M inside it with its vector, by the contour integrals of W.-J. Beyn (arXiv:1003.1580, Linear Algebra Appl.
2012, doi:10.1016/j.laa.2011.03.030). The poles of det M (rt_shoot_poles.py) are no poles of the inverse and do not enter.
Singular values under 1e-12 of the largest entry of M^-1 V are rounding, so an empty ellipse gives no zeros. For each zero:
  shift       how far it moves with every second point of the ellipse left out, a measure of its error
--out writes the vectors, for `rtshoot modes STATE --vectors=VECTORS --refine=2 --out=REFINED`, whose LOG holds |M v| / |M| |v|.
A real zero's vector is written as exactly real, so that the refinement forms real matrices, at half the cost.
Zeros outside the ellipse or --im are dropped; the rates repeat modulo i, so the default holds each once and conjugates apart.

ring reads the determinants a log of `rtshoot modes STATE --beyn=re,0,a,b,points,0` has on an ellipse about a real rate, and counts
the zeros less the poles inside by the turns of det M's phase, less that of e^p, p a polynomial fitted to ln|det M|. It exits 1
where the phase turns by a quarter turn or more between two points, where the log's plans are not settled, or where the count is
not N. --mutate=zero multiplies det M by rate - re, one more zero. With SOLUTION and STATE it puts the count into rt_rings.csv.

lift puts the vectors of STATE with Re rate above --real on STATE2's points of t (the same solution and nodes at another
M), to start a refinement there.

kinds takes the refined vectors and says what each is, with a row in the CSV for each with |M v| / |M| |v| under 1e-5:
  constraint  the linearized constraint at the nodes (the part of Omega_1^+- the system does not impose), over the size of its
              terms. A mode of the Einstein equations has a small one that falls with M; a mode of the unconstrained system
              alone has one of order 1. --mutate=w scales the vector's omega_1 by 1.01: written
              to a copy of the table, at the larger M only, check must fail on that copy
  angle       the sine of the angle to the nearest of the three gauge vectors: the conformal maps f of u and v with f = 1 (a shift
              of u, rate mu), f = s (the origin of t, rate 0) and f = s^2 (rate -mu), as they act on the seven fields, times
              exp(-i q t) with q = 0 or 1/2, the half-integer next to Im rate
  kind        gauge for an angle under 1e-2, physical for a constraint under 0.01, violates for one over 0.5 or one that
              did not fall by half from the CSV's next smaller M, and unresolved else: a larger M decides
"""
import csv
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "data", "rt_modes.csv")
BOXES = os.path.join(HERE, "data", "rt_boxes.csv")
COLS = ["solution", "D", "M", "rate", "rate_im", "mu", "lambda", "lambda_im", "gamma", "kind", "basis", "residual", "constraint", "angle",
        "state_residual", "seconds"]
BOX_COLS = ["solution", "D", "M", "re0", "re1", "im0", "im1", "winding", "sum", "sum_im", "poles", "poles_sum", "poles_sum_im", "values",
            "seconds", "ratio"]
RINGS = os.path.join(HERE, "data", "rt_rings.csv")
RING_COLS = ["solution", "D", "M", "mu", "re", "a", "b", "points", "count", "poles", "step", "ratio"]
RATIO = re.compile(r"ratio to a coarser plan within (\S+) of 1")
SCAN = re.compile(r"scan (\S+) ln\|det\| \S+ sign ([+-])")
HEAD = re.compile(r"modes: D (\S+) M (\d+) mu (\S+) Delta (\S+)")
ROW = re.compile(r"from \S+ rate (\S+) (\S+)i, lambda (\S+) (\S+)i, 1/lambda [^,;]+(?:, det (\S+?))?; (\d+) s")


def load(path):
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return [{"basis": ""} | r for r in csv.DictReader(f)]


def add(sol, logs, path):
    rows = load(path)
    for log in logs:
        head = None
        for line in open(log):
            if m := HEAD.search(line):
                head = m
            elif m := ROW.search(line):
                D, M, mu, _ = head.groups()
                a, b, la, lb = (float(v) for v in m.groups()[:4])
                im = lambda v: "0" if abs(v) < 1e-12 else repr(v)
                gauge = abs(a - float(mu)) < 1e-3 and abs(b) < 1e-3
                new = dict(zip(COLS, [sol, D, M, repr(a), im(b), mu, repr(la), im(lb), repr(1 / la) if im(b) == "0" else "",
                                      "gauge: shift of u" if gauge else "physical" if sol == "1" else "other", "", "", "", "", "", m[6]]))
                rows = [r for r in rows if r["basis"] == "sign" or not ((r["solution"], r["D"], r["M"]) == (sol, D, M) and math.hypot(
                    float(r["rate"]) - a, float(r["rate_im"]) - b) < 1e-3)] + [new]
    save(path, rows)


def modes(rows):
    return [r for r in rows if r["basis"] != "sign"]


def closes(box, rows):
    """Whether the zeros of the table inside a box account for its winding number and sum: (the zeros, yes or no)"""
    b = [float(box[k]) for k in ("re0", "re1", "im0", "im1")]
    inside = [r for r in modes(rows) if (r["solution"], float(r["D"]), r["M"]) == (box["solution"], float(box["D"]), box["M"]) and
              b[0] < float(r["rate"]) < b[1] and b[2] < float(r["rate_im"]) < b[3]]
    total = sum(complex(float(r["rate"]), float(r["rate_im"])) for r in inside) - complex(float(box["poles_sum"]), float(box["poles_sum_im"]))
    return inside, int(box["winding"]) == len(inside) - int(box["poles"]) and abs(
        total - complex(float(box["sum"]), float(box["sum_im"]))) < 0.005


def set_basis(rows, boxes):
    counted = [id(r) for b in boxes for inside, ok in [closes(b, rows)] if ok for r in inside]
    for r in modes(rows):
        r["basis"] = "winding" if id(r) in counted else "found"


def add_boxes(sol, state, logs, path):
    from rt_shoot_poles import BOX, inside, poles
    ps, at, mu = poles(state)
    rows = load(path)
    for log in logs:
        for line in open(log):
            if m := HEAD.search(line):
                head = m
            elif m := BOX.search(line):
                ratio = RATIO.search(line)
                if m[6] != "resolved" or not ratio or float(head[1]) != at or abs(float(head[3]) - mu) > 1e-9:
                    sys.exit(f"{log}: a box that is not resolved, has no ratio to a coarser plan, or is of another state than {state}")
                p = inside(ps, [float(v) for v in m.groups()[:4]])
                new = [sol, f"{at:.17g}", head[2], *m.groups()[:5], m[7], m[8], str(len(p)), f"{sum(p).real:.6f}", f"{sum(p).imag:.6f}", m[9], m[10],
                       ratio[1]]
                rows = [r for r in rows if [r[k] for k in BOX_COLS[:7]] != new[:7]] + [dict(zip(BOX_COLS, new))]
    rows.sort(key=lambda r: (int(r["solution"]), float(r["D"]), int(r["M"]), float(r["re0"]), float(r["re1"])))
    write(path, BOX_COLS, rows)


def misses(h, z):
    """How far a state misses its equations"""
    from rt_shoot_check import mismatch
    return f"{mismatch(h, z, ends=True, log=lambda s: None)[0]:.1e}"


def states(sol, files, path):
    from rt_shoot import read
    rows = load(path)
    for f in files:
        h, z = read(f)
        mine = [r for r in rows if (r["solution"], float(r["D"]), r["M"]) == (sol, h["D"], str(h["M"]))
                and abs(float(r["mu"]) - float(z.sum(axis=0)[-1])) < 1e-15]
        if not mine:
            sys.exit(f"{f}: no row of solution {sol} at D {h['D']} and M {h['M']} has its mu")
        left = misses(h, z)
        for r in mine:
            r["state_residual"] = left
        print(f"{os.path.basename(f)}: {left} for {len(mine)} rows")
    save(path, rows)


def signs(sol, state, log, path):
    from rt_shoot import read
    h, z = read(state)
    left = misses(h, z)
    rows = load(path)
    text = open(log).read()
    if len(RATIO.findall(text)) != len(HEAD.findall(text)) or any(float(r) >= 0.5 for r in RATIO.findall(text)):
        sys.exit(f"{log}: a scan whose determinants differ from those of a coarser plan, or without the comparison")
    for line in text.splitlines():
        if m := HEAD.search(line):
            here, M, mu = (float(m[1]), int(m[2])) == (h["D"], h["M"]), m[2], m[3]
        elif (m := SCAN.search(line)) and here:
            D = f"{h['D']:.17g}"
            new = dict.fromkeys(COLS, "") | dict(solution=sol, D=D, M=M, rate=repr(round(float(m[1]), 12)), rate_im="0", mu=mu,
                                                 kind="det > 0" if m[2] == "+" else "det < 0", basis="sign", state_residual=left)
            rows = [r for r in rows if [r[k] for k in ("solution", "D", "M", "rate", "basis")] != [sol, D, M, new["rate"], "sign"]] + [new]
    save(path, rows)


def write(path, cols, rows):
    with open(path + ".tmp", "w", newline="") as f:
        w = csv.DictWriter(f, cols, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".tmp", path)
    print(f"{path}: {len(rows)} rows")


def save(path, rows):
    set_basis(rows, load(BOXES))
    rows.sort(key=lambda r: (int(r["solution"]), float(r["D"]), int(r["M"]), float(r["rate_im"]), float(r["rate"])))
    write(path, COLS, rows)


def mutated(rows, boxes, rings, how):
    if how == "drop":
        rows.remove(next(r for r in rows if r["basis"] == "winding" and r["kind"] == "physical"))
    elif how == "basis":
        next(r for r in rows if r["basis"] == "found" and r["kind"] == "physical")["basis"] = "winding"
    elif how == "sign":
        r = next(r for r in rows if r["basis"] == "sign")
        r["kind"] = {"det > 0": "det < 0", "det < 0": "det > 0"}[r["kind"]]
    elif how == "ratio":
        boxes[0]["ratio"] = "0.6"
    elif how == "ring":
        rings[0]["count"] = str(int(rings[0]["count"]) + 1)
    elif how == "stays":
        for r in modes(rows):
            q = coarser(rows, r["solution"], float(r["D"]), int(r["M"]), complex(float(r["rate"]), float(r["rate_im"])))
            if q and r["constraint"] and q["constraint"]:
                r["constraint"] = q["constraint"]
    elif how:
        sys.exit(f"--mutate={how}: drop, basis, sign, ratio, ring or stays")


def check_basis(rows, boxes):
    """The number of boxes that do not close, rows with another basis than the boxes give, and signs that are not as expected"""
    bad = 0
    for b in boxes:
        inside, ok = closes(b, rows)
        ok &= float(b.get("ratio") or "inf") < 0.5
        bad += not ok
        print(f"solution {b['solution']} D {b['D'][:12]:12s} M {b['M']:>3s} box {b['re0']}..{b['re1']} + ({b['im0']}..{b['im1']})i: winding "
              f"{b['winding']}, {len(inside)} zeros, {b['poles']} poles, ratio within {b.get('ratio') or '?'} of 1{'' if ok else ' FAIL'}")
    was = [r["basis"] for r in modes(rows)]
    set_basis(rows, boxes)
    for a, r in zip(was, modes(rows)):
        if a != r["basis"]:
            bad += 1
            print(f"solution {r['solution']} D {r['D']} M {r['M']} rate {r['rate']}: {a}, but the boxes give {r['basis']} FAIL")
    at = {}
    for r in rows:
        if r["basis"] == "sign":
            at.setdefault((r["solution"], r["M"]), {}).setdefault(r["D"], {})[float(r["rate"])] = r["kind"]
    for (sol, M), by_D in at.items():
        for D, s in by_D.items():
            x = sorted(s)
            flips = [(a, b) for a, b in zip(x, x[1:]) if s[a] != s[b]]
            ok = len(flips) == 1 and flips[0][0] < 0 < flips[0][1]
            same = all(s[a] == t[a] for t in by_D.values() for a in s if a in t)
            bad += not ok or not same
            print(f"solution {sol} D {D[:12]:12s} M {M:>3s} det M at {', '.join(f'{a:+g}' for a in x)}: {' '.join(s[a][4] for a in x)}"
                  f"{'' if ok else ' FAIL: not one change, at 0'}{'' if same else ' FAIL: another sign at another D'}")
    return bad


def in_ring(z, re0, a, b):
    return ((z.real - re0) / a) ** 2 + (z.imag / b) ** 2 < 1


def check_rings(rows, rings):
    """The number of ellipses whose count is not that of the table's zeros and the gauge zeros inside, less the poles"""
    bad = 0
    for g in rings:
        e = [float(g[k]) for k in ("re", "a", "b")]
        zeros = [0j, complex(float(g["mu"]))]
        for r in modes(rows):
            if (r["solution"], float(r["D"]), r["M"]) == (g["solution"], float(g["D"]), g["M"]):
                z = complex(float(r["rate"]), float(r["rate_im"]))
                zeros += [w for w in {z, z.conjugate()} if all(abs(w - v) > 1e-6 for v in zeros)]
        n = sum(in_ring(z, *e) for z in zeros)
        ok = int(g["count"]) == n - int(g["poles"]) and float(g["ratio"]) < 0.5 and float(g["step"]) < math.pi / 2
        bad += not ok
        print(f"solution {g['solution']} D {g['D'][:12]:12s} M {g['M']:>3s} ellipse about {g['re'][:8]}, {g['a']} by {g['b']}: winding {g['count']}, "
              f"{n} zeros, {g['poles']} poles, ratio within {g['ratio']} of 1{'' if ok else ' FAIL'}")
    return bad


def check(path, bar, how=None):
    rows, boxes, rings = load(path), load(BOXES), load(RINGS)
    mutated(rows, boxes, rings, how)
    bad = check_basis(rows, boxes) + check_rings(rows, rings)
    for r in rows:
        if not r["state_residual"]:
            bad += 1
            print(f"solution {r['solution']} D {r['D']} M {r['M']} rate {r['rate']}: no state_residual FAIL")
    rows = modes(rows)
    ref = {}
    with open(os.path.join(HERE, "..", "..", "hp", "data", "gamma_all.csv")) as f:
        for r in csv.DictReader(f):
            if r["err"] and (float(r["D"]) not in ref or float(r["err"]) < ref[float(r["D"])][1]):
                ref[float(r["D"])] = (float(r["gamma"]), float(r["err"]))

    def line(r, what, d, b):
        nonlocal bad
        bad += abs(d) > b
        print(f"solution {r['solution']} D {r['D'][:12]:12s} M {r['M']:>3s} {what:34s} {d:+.1e} (bar {b:.1e}){' FAIL' if abs(d) > b else ''}")
    top = {}
    for r in rows:
        k = (r["solution"], r["D"])
        top[k] = max(top.get(k, 0), int(r["M"]))
    for r in rows:
        q = coarser(rows, r["solution"], float(r["D"]), int(r["M"]), complex(float(r["rate"]), float(r["rate_im"])))
        true = r["kind"] not in ("violates", "unresolved")
        if q and r["constraint"] and q["constraint"] and q["kind"] != "violates" and (true or q["kind"] != "unresolved"):
            near = max(float(w["constraint"]) for w in rows if w["constraint"] and all(w[c] == q[c] for c in ("solution", "M", "kind"))
                       and abs(float(w["D"]) - float(r["D"])) <= 0.1 * (float(r["D"]) - 3) and abs(float(w["rate"]) - float(q["rate"])) < 0.05)
            line(r, f"rate {float(r['rate']):.4f} constraint over M {q['M']}'s", float(r["constraint"]) / near, 0.5)
        if not true:
            continue
        if r["kind"] == "gauge: shift of u" and r["rate_im"] == "0":
            line(r, "gauge rate minus mu", float(r["rate"]) - float(r["mu"]),
                 bar if int(r["M"]) == top[r["solution"], r["D"]] else 1e-6)
        elif r["kind"] == "physical" and r["solution"] == "1" and float(r["rate"]) > 0 and (
                float(r["D"]) in ref and int(r["M"]) == top[r["solution"], r["D"]]):
            g, e = ref[float(r["D"])]
            line(r, "gamma minus gamma_all.csv", float(r["gamma"]) - g, max(e, bar))
        if q and q["kind"] not in ("violates", "unresolved") and int(r["M"]) == top[r["solution"], r["D"]]:
            line(r, f"rate {float(r['rate']):.4f} minus that of M {q['M']}",
                 math.hypot(float(r["rate"]) - float(q["rate"]), float(r["rate_im"]) - float(q["rate_im"])), 1e-6)
    print("FAIL" if bad or not rows else "ok")
    sys.exit(1 if bad or not rows else 0)


def cut(s, X, tol):
    """The size below which a singular value is noise: tol times the largest, or the rounding of the sum over X"""
    return max(tol * s[0], 1e-12 * np.abs(X).max())


def beyn(rates, X, W, tol):
    """(zeros, vectors) from M^-1 V at the points `rates` with weights W, and the singular values of the zeroth moment"""
    c = rates.mean()
    a = np.abs(rates - c).max()
    A0, A1 = (np.tensordot(W * ((rates - c) / a) ** p, X, axes=(0, 0)) for p in (0, 1))
    U, s, Vh = np.linalg.svd(A0, full_matrices=False)
    k = int((s > cut(s, X, tol)).sum())
    U, V = U[:, :k], Vh[:k].conj().T
    e, Q = np.linalg.eig(U.conj().T @ A1 @ V / s[:k])
    return c + a * e, U @ Q, s


def constraint(D, mu, nodes, z, v, rate, M):
    """The largest linearized constraint of the vector v at the nodes over the largest of its terms"""
    n3, n2 = D - 3, D - 2
    k = np.fft.fftfreq(M, 1 / M)
    k[M // 2] = 0
    worst = size = 0.0
    for i, x in enumerate(nodes):
        y, u = (np.asarray(q)[(3 + 7 * i) * M:(10 + 7 * i) * M].reshape(7, M) for q in (z, v))

        def quad(f):
            w, s2, d2, s3, d3, s4, d4 = f
            r1 = 2 * n3 * (w * w + d2 * d2) - 4 * n2 * w * s2 + 4 * (s3 * w + d3 * d2) - 2 * (s4 * s4 + d4 * d4)
            return -x * r1 / 8 + (d3 * w + s3 * d2 - w * d2 - s4 * d4) / 2
        t = [np.fft.ifft(1j * k * np.fft.fft(u[0])) + rate * u[0], mu * (1 - n2) * u[0], (quad(y + u) - quad(y - u)) / 2]
        worst, size = max(worst, np.abs(sum(t)).max()), max([size] + [np.abs(q).max() for q in t])
    return worst / size


def gauge(h, z, mu, q):
    """The three gauge vectors over the nodes, for the images of their rates at i q.

    With T = -e^(-mu t), x = xi e^(-mu t), u = T - x, v = T + x and o = e^(mu t) omega / (2 mu), Omega_i^+- lose mu, and the maps
    u -> f(u), v -> f(v) take solutions to solutions: omega_2^+ - 1/(2x) and omega_4^+ take the factor f'(v), omega_2^- - 1/(2x)
    and omega_4^- the factor f'(u), omega_1 - omega_2^+ - omega_2^- + 1/x the factor sqrt(f'(u) f'(v)), by Omega_2's quadratic
    (D - 3) ((omega_1 - omega_2^+ - omega_2^-)^2 - 2 omega_2^+ omega_2^-) - 2 (D - 1) omega_2^+ omega_2^-; omega_3^+- take f'
    and add -+ f''/2, by Omega_5. To first order, with X = f(u) d/du + f(v) d/dv: delta omega_2^+ = X omega_2^+ +
    f'(v) omega_2^+ + (f(v) - f(u)) / (4 x^2) - f'(v) / (2x), and so on; for f = s^2 the last two make -1.
    """
    from rt_shoot_check import Eqs, unpack_z
    M = h["M"]
    _, st, _, _ = unpack_z(h, z)
    e = Eqs(h["D"], mu, M)
    ph = np.exp(-1j * q * 2 * np.pi * np.arange(M) / M)
    out = {"shift of u": [], "origin of t": [], "f = s^2": []}
    for x, y in zip(h["nodes"], st):
        dt = np.array([e.dt(f, i > 4) for i, f in enumerate(y)])
        dx = e.rhs(x, y.ravel()).reshape(7, M)
        side = np.array([0, 1, -1, 1, -1, 1, -1])[:, None]
        more = 2 * mu * mu * np.array([0 * y[0] + x * (y[1] - y[2]) / mu] + [np.full(M, s) for s in (-1.0, 1, -1, 1, 0, 0)])
        for k, g in (("shift of u", dt + mu * (x * dx + y)), ("origin of t", dt), ("f = s^2", (1 + x * x) * (dt + mu * y)
                     - mu * x * (1 - x * x) * dx - 2 * mu * (1 - side * x) * y + more)):
            out[k].append(g[0])
            for i in (1, 3, 5):
                out[k] += [g[i] + g[i + 1], g[i] - g[i + 1]]
    return {k: (np.array(g) * ph).ravel() for k, g in out.items()}


def sine(g, v):
    c = np.vdot(g, v) / np.vdot(g, g)
    return np.linalg.norm(v - c * g) / np.linalg.norm(v)


def zeros(state, path, im, out=None, tol=1e-9):
    from rt_shoot import read
    h, z = read(state)
    z = z.sum(axis=0)
    D, M, mu = h["D"], h["M"], float(z[-1])
    n, cols, pts = np.fromfile(path, "<u8", 3)
    a = np.fromfile(path, "<f8", offset=24).reshape(pts, 2 + 2 * n * cols)
    rates = a[:, 0] + 1j * a[:, 1]
    X = a[:, 2:].reshape(pts, cols, 2, n)
    X = (X[:, :, 0] + 1j * X[:, :, 1]).transpose(0, 2, 1)
    c = rates.mean()
    ax, ay = (np.sqrt(2 * np.mean(q * q)) for q in ((rates - c).real, (rates - c).imag))
    # (1 / 2 pi i) d rate = W d theta over the trapezoidal rule's points
    W = (-ax * (rates - c).imag / ay + 1j * ay * (rates - c).real / ax) / (1j * pts)
    e, V, s = beyn(rates, X, W, tol)
    half, _, _ = beyn(rates[::2], X[::2], 2 * W[::2], tol)
    De = 4 * math.pi * mu + 2 * math.pi * z[M:2 * M].mean()
    k = int((s > cut(s, X, tol)).sum())
    if k == 0:
        print(f"{os.path.basename(state)}: D {D:.6g} M {M}: no zero in the ellipse, the largest singular value {s[0]:.0e} is rounding "
              f"beside entries up to {np.abs(X).max():.0e}")
        return
    print(f"{os.path.basename(state)}: D {D:.6g} M {M} mu {mu:.12f} Delta {De:.12f}; {pts} points, "
          + (f"singular values fall by {s[k - 1] / s[k]:.0e} after the {k} kept of {cols}" if k < cols else
             f"all {cols} singular values are above {tol:.0e}: INCOMPLETE, more columns or a smaller ellipse"))
    print("   rate                               lambda                      shift")
    vectors = []
    for r, v in sorted(zip(e, V.T), key=lambda q: (round(q[0].imag, 6), q[0].real)):
        if ((r - c).real / ax) ** 2 + ((r - c).imag / ay) ** 2 > 1 or not im[0] <= r.imag <= im[1]:
            continue
        v = v / v[np.abs(v).argmax()]
        if abs(r.imag) < 1e-9 and np.abs(v.imag).max() < 1e-3:
            r, v = complex(r.real), v.real + 0j
        vectors.append((r, v))
        la = r * 4 * math.pi / De
        print(f"   {r.real:.12f} {r.imag:+.12f}i   {la.real:.8f} {la.imag:+.8f}i   {np.abs(half - r).min():.1e}")
    if out:
        with open(out, "wb") as f:
            np.array([len(vectors), n], "<u8").tofile(f)
            for r, v in vectors:
                np.concatenate([[r.real, r.imag], v.real, v.imag]).astype("<f8").tofile(f)


def lift(state, path, state2, out, least):
    from rt_shoot import read, regrid
    h, h2 = read(state)[0], read(state2)[0]
    if (h["D"], h["nodes"]) != (h2["D"], h2["nodes"]):
        sys.exit("lift: the states differ in D or in the nodes")
    k, n = (int(q) for q in np.fromfile(path, "<u8", 2))
    a = np.fromfile(path, "<f8", offset=16).reshape(k, 2 + 2 * n)
    a = a[a[:, 0] > least]
    new = [np.concatenate([row[:2]] + [regrid(np.r_[v, 0.0], h["M"], h2["M"], len(h["nodes"]))[:-1] for v in (row[2:2 + n], row[2 + n:])])
           for row in a]
    with open(out, "wb") as f:
        np.array([len(new), (len(new[0]) - 2) // 2], "<u8").tofile(f)
        np.array(new, "<f8").tofile(f)
    print(f"{out}: {len(new)} of {k} vectors, M {h['M']} to {h2['M']}")


VEC = re.compile(r"vector (\d+)\b.*\|M v\| / \|M\| \|v\| (?:= )?([^;\s]+)(?:; (\d+) s)?")


def coarser(rows, sol, D, M, r):
    """The nearest row at the next smaller M within 1e-2 of the rate r, or None"""
    near = [w for w in modes(rows) if w["solution"] == sol and float(w["D"]) == D and int(w["M"]) < M and
            abs(complex(float(w["rate"]), float(w["rate_im"])) - r) < 1e-2]
    M = max((int(w["M"]) for w in near), default=0)
    return min((w for w in near if int(w["M"]) == M), key=lambda w: abs(complex(float(w["rate"]), float(w["rate_im"])) - r), default=None)


def kinds(sol, state, path, log, out, mutate):
    from rt_shoot import read
    h, parts = read(state)
    z = parts.sum(axis=0)
    M, mu = h["M"], float(z[-1])
    De = 4 * math.pi * mu + 2 * math.pi * z[M:2 * M].mean()
    k, n = (int(q) for q in np.fromfile(path, "<u8", 2))
    a = np.fromfile(path, "<f8", offset=16).reshape(k, 2 + 2 * n)
    res = {int(m[1]): (m[2], m[3] or "") for m in VEC.finditer(open(log).read())}
    rows, left = load(out) if out else [], misses(h, parts)
    print(f"{os.path.basename(state)}: D {h['D']:.6g} M {M} mu {mu:.15f}")
    for q, row in enumerate(a):
        r, v = complex(row[0], row[1]), row[2:2 + n] + 1j * row[2 + n:]
        if mutate == "w":
            for i in range(len(h["nodes"])):
                v[(3 + 7 * i) * M:(4 + 7 * i) * M] *= 1.01
        if float(res[q][0]) > 1e-5:
            print(f"  {r.real:+.12f} {r.imag:+.12f}i  |Mv| {res[q][0]}: not converged, left out")
            continue
        c = constraint(h["D"], mu, h["nodes"], z[:-1], v, r, M)
        nodes = v[3 * M:(3 + 7 * len(h["nodes"])) * M]
        angle, name = min((sine(g, nodes), name) for name, g in gauge(h, parts, mu, round(2 * r.imag) / 2).items())
        old = coarser(rows, sol, h["D"], M, r)
        stays = bool(old and old["constraint"] and c > 0.5 * float(old["constraint"]))
        kind = (f"gauge: {name}" if angle < 1e-2 else "physical" if c < 0.01 else "violates" if c > 0.5 or stays else "unresolved")
        la = r * 4 * math.pi / De
        print(f"  {r.real:+.12f} {r.imag:+.12f}i  lambda {la.real:+.10f} {la.imag:+.10f}i  |Mv| {res[q][0]:>7s}  constraint {c:.1e}  "
              f"angle {angle:.1e}  {kind}")
        im = "0" if abs(r.imag) < 1e-11 else repr(r.imag)
        new = dict(zip(COLS, [sol, f"{h['D']:.17g}", str(M), repr(r.real), im, f"{mu:.16f}", repr(la.real), "0" if im == "0" else repr(la.imag),
                              repr(1 / la.real) if im == "0" and kind == "physical" else "", kind, "", res[q][0], f"{c:.1e}", f"{angle:.1e}",
                              left, res[q][1]]))
        rows = [w for w in rows if w["basis"] == "sign" or not ((w["solution"], float(w["D"]), w["M"]) == (sol, h["D"], str(M)) and math.hypot(
            float(w["rate"]) - r.real, float(w["rate_im"]) - r.imag) < 1e-6)] + [new]
    if out and mutate and os.path.realpath(out) == os.path.realpath(CSV):
        sys.exit("kinds: --mutate writes to a copy of the table only, give another --csv")
    if out:
        save(out, rows)


def ring(log, count=None, mutate=None, sol=None, state=None, path=RINGS, deg=6):
    text = open(log).read()
    a = np.array([[float(v) for v in m] for m in re.findall(r"^  at (\S+) (\S+)i ln\|det\| (\S+) arg (\S+)$", text, re.M)])
    ratio = re.search(r"within (\S+) of 1", text)
    z, ln, arg = a[:, 0] + 1j * a[:, 1], a[:, 2], a[:, 3]
    mid = (z.real.max() + z.real.min()) / 2
    if mutate == "zero":
        ln, arg = ln + np.log(abs(z - mid)), arg + np.angle(z - mid)
    # the points run counterclockwise over the upper half; the lower half has the conjugate values
    low = z.imag > 0
    z, ln, arg = (np.concatenate([v, w[low][::-1]]) for v, w in ((z, z.conj()), (ln, ln), (arg, -arg)))
    u = ((z - mid) / abs(z - mid).max())[:, None] ** np.arange(deg + 1)
    p = np.linalg.lstsq(u.real, ln, rcond=None)[0]
    g = arg - (u @ p).imag
    step = np.angle(np.exp(1j * (np.roll(g, -1) - g)))
    turns = step.sum() / (2 * math.pi)
    ok = ratio and float(ratio[1]) < 0.5 and abs(step).max() < math.pi / 2 and count in (None, round(turns))
    print(f"{len(z)} points about {mid:.4g}: {round(turns)} zeros less poles ({turns:.6f} turns), at most {abs(step).max():.2f} rad between two "
          f"points, ratio to a coarser plan {ratio[1] if ratio else 'missing'}: {'ok' if ok else 'FAILED'}")
    if not ok:
        sys.exit(1)
    if state:
        from rt_shoot_poles import inside, poles
        ps, at, mu = poles(state)
        h = HEAD.search(text)
        if float(h[1]) != at or abs(float(h[3]) - mu) > 1e-9:
            sys.exit(f"{log}: another state than {state}")
        # the points lie half a step off the ends of the axes
        c = math.cos(math.pi / len(z))
        e = [round(float(v), 9) for v in (mid, (z.real.max() - mid) / c, z.imag.max() / c)]
        n = sum(in_ring(p, *e) for p in inside(ps, [e[0] - e[1], e[0] + e[1], -e[2], e[2]]))
        new = [sol, f"{at:.17g}", h[2], h[3], *map(repr, e), str(len(z)), str(round(turns)), str(n), f"{abs(step).max():.2f}", ratio[1]]
        rows = [r for r in load(path) if [r[k] for k in RING_COLS[:7]] != new[:7]] + [dict(zip(RING_COLS, new))]
        rows.sort(key=lambda r: (int(r["solution"]), float(r["D"]), int(r["M"]), float(r["re"]), float(r["a"])))
        write(path, RING_COLS, rows)


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    if pos[:1] == ["add"] and len(pos) > 2:
        add(pos[1], pos[2:], kw.get("csv", CSV))
    elif pos[:1] == ["zeros"] and len(pos) == 3:
        zeros(pos[1], pos[2], [float(v) for v in kw.get("im", "-0.02,0.52").split(",")], kw.get("out"), float(kw.get("cut", 1e-9)))
    elif pos[:1] == ["ring"] and len(pos) == 2:
        ring(pos[1], int(kw["count"]) if "count" in kw else None, kw.get("mutate"))
    elif pos[:1] == ["ring"] and len(pos) == 4 and not kw.get("mutate"):
        ring(pos[3], sol=pos[1], state=pos[2], path=kw.get("rings", RINGS))
    elif pos[:1] == ["lift"] and len(pos) == 5:
        lift(*pos[1:], float(kw.get("real", -0.05)))
    elif pos[:1] == ["kinds"] and len(pos) == 5:
        kinds(*pos[1:], kw.get("csv"), kw.get("mutate"))
    elif pos == ["check"]:
        check(kw.get("csv", CSV), float(kw.get("bar", 1e-9)), kw.get("mutate"))
    elif pos[:1] == ["boxes"] and len(pos) > 3:
        add_boxes(pos[1], pos[2], pos[3:], kw.get("boxes", BOXES))
        save(kw.get("csv", CSV), load(kw.get("csv", CSV)))
    elif pos[:1] == ["states"] and len(pos) > 2:
        states(pos[1], pos[2:], kw.get("csv", CSV))
    elif pos[:1] == ["signs"] and len(pos) == 4:
        signs(*pos[1:], kw.get("csv", CSV))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
