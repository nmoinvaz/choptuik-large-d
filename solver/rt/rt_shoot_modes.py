"""The growing modes `rtshoot modes` finds, as a table, and their check.

    python3 solver/rt/rt_shoot_modes.py add SOLUTION LOG ... [--csv=solver/rt/data/rt_modes.csv]
    python3 solver/rt/rt_shoot_modes.py check [--csv=...] [--bar=1e-9]
    python3 solver/rt/rt_shoot_modes.py zeros STATE FILE [--im=-0.02,0.52] [--cut=1e-9] [--out=VECTORS]
    python3 solver/rt/rt_shoot_modes.py lift STATE VECTORS STATE2 OUT [--real=-0.05]
    python3 solver/rt/rt_shoot_modes.py kinds SOLUTION STATE VECTORS LOG [--csv=...] [--mutate=w]

add reads the logs of `rtshoot modes STATE --rates=...` (one state each, or several one after another) and puts a row per zero of
det M into the CSV; a row of the same solution, D, M and rate is replaced. rate is per unit of RT's t, lambda = (4 pi / Delta) rate
per unit of our tau, and gamma = 1 / lambda for a real one. residual is |M v| / (|M| |v|) of the
zero's vector, constraint its linearized constraint and angle the sine of its angle to the nearest gauge vector, both relative; a row
made by add has none of the three. The gauge vector of f = s^2 sits at a pole of det M (omega_3, order 0), so its residual stays
near 1e-6.

check, exit 1 when one fails: a gauge row's rate is mu, to the bar at the largest M and to 1e-6 below it; the first solution's gamma at its largest
M is hp/data/gamma_all.csv's, best row at that D, to that row's error or the bar, whichever is larger; the rates of
the largest two M of a mode agree to 1e-6; and a mode's constraint falls by half or more from each M to the next. A zero that
violates the constraint at both M is no mode and is not compared. A log made with --mutate=coef must fail the second.

zeros takes FILE of `rtshoot modes STATE --beyn=re,im,a,b,points,columns --out=FILE`, the columns M(rate)^-1 V on an ellipse, and
gives every zero of det M inside it with its vector, by the contour integrals of W.-J. Beyn (arXiv:1003.1580, Linear Algebra Appl.
2012, doi:10.1016/j.laa.2011.03.030). The poles of det M (rt_shoot_poles.py) are no poles of the inverse and do not enter.
Singular values under 1e-12 of the largest entry of M^-1 V are rounding, so an empty ellipse gives no zeros. For each zero:
  shift       how far it moves with every second point of the ellipse left out, a measure of its error
--out writes the vectors, for `rtshoot modes STATE --vectors=VECTORS --refine=2 --out=REFINED`, whose LOG holds |M v| / |M| |v|.
Zeros outside the ellipse or --im are dropped; the rates repeat modulo i, so the default holds each once and conjugates apart.

lift puts the vectors of STATE with Re rate above --real on STATE2's points of t (the same solution and nodes at another M), to
start a refinement there.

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
COLS = ["solution", "D", "M", "rate", "rate_im", "mu", "lambda", "lambda_im", "gamma", "kind", "residual", "constraint", "angle", "seconds"]
HEAD = re.compile(r"modes: D (\S+) M (\d+) mu (\S+) Delta (\S+)")
ROW = re.compile(r"from \S+ rate (\S+) (\S+)i, lambda (\S+) (\S+)i, 1/lambda [^,;]+(?:, det (\S+?))?; (\d+) s")


def load(path):
    return list(csv.DictReader(open(path))) if os.path.exists(path) else []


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
                                      "gauge: shift of u" if gauge else "physical" if sol == "1" else "other", "", "", "", m[6]]))
                rows = [r for r in rows if not ((r["solution"], r["D"], r["M"]) == (sol, D, M) and math.hypot(
                    float(r["rate"]) - a, float(r["rate_im"]) - b) < 1e-3)] + [new]
    save(path, rows)


def save(path, rows):
    rows.sort(key=lambda r: (int(r["solution"]), float(r["D"]), int(r["M"]), float(r["rate_im"]), float(r["rate"])))
    with open(path + ".tmp", "w", newline="") as f:
        w = csv.DictWriter(f, COLS, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".tmp", path)
    print(f"{path}: {len(rows)} rows")


def check(path, bar):
    rows, bad = load(path), 0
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
            line(r, f"rate {float(r['rate']):.4f} constraint over M {q['M']}'s", float(r["constraint"]) / float(q["constraint"]), 0.5)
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
        vectors.append((r, v / np.abs(v).max()))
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
    near = [w for w in rows if w["solution"] == sol and float(w["D"]) == D and int(w["M"]) < M and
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
    rows = load(out) if out else []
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
                              repr(1 / la.real) if im == "0" and kind == "physical" else "", kind, res[q][0], f"{c:.1e}", f"{angle:.1e}", res[q][1]]))
        rows = [w for w in rows if not ((w["solution"], float(w["D"]), w["M"]) == (sol, h["D"], str(M)) and math.hypot(
            float(w["rate"]) - r.real, float(w["rate_im"]) - r.imag) < 1e-6)] + [new]
    if out and mutate and os.path.realpath(out) == os.path.realpath(CSV):
        sys.exit("kinds: --mutate writes to a copy of the table only, give another --csv")
    if out:
        save(out, rows)


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    if pos[:1] == ["add"] and len(pos) > 2:
        add(pos[1], pos[2:], kw.get("csv", CSV))
    elif pos[:1] == ["zeros"] and len(pos) == 3:
        zeros(pos[1], pos[2], [float(v) for v in kw.get("im", "-0.02,0.52").split(",")], kw.get("out"), float(kw.get("cut", 1e-9)))
    elif pos[:1] == ["lift"] and len(pos) == 5:
        lift(*pos[1:], float(kw.get("real", -0.05)))
    elif pos[:1] == ["kinds"] and len(pos) == 5:
        kinds(*pos[1:], kw.get("csv"), kw.get("mutate"))
    elif pos == ["check"]:
        check(kw.get("csv", CSV), float(kw.get("bar", 1e-9)))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
