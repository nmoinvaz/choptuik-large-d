#!/usr/bin/env python3
"""far_box_review2.py: planted faults against the box tools of the author (far_box_close.py, far_box_join.py, far_box_node.py), second round of proof/A_far_box_review.md (#89).

    far_box_review2.py run [--only=F1,F2,...] [--out=OUT.json]    each fault prints CAUGHT or NOT CAUGHT; exit 0 always (the verdicts are the output), 2 on a crash
    far_box_review2.py run --mutate=nofault                         F1 and F2 with the fault removed: both must then say CAUGHT

F1  own inverse: a node's constants built with the node's own inverse (what far_box_node.py does: far_weighted_whole.Whole.block takes inv(M)) instead of X'(e_i) from K terms
F2  H_g: a bump of g between nodes with the node maximum small; the sup step with B = Bg x node maximum (ell_g, hypothesis H_g) against the true maximum
F3  G / a_dag < lambda: the closing test's margin against the planted majorant when a_dag is below lambda
F4  field constants by the nodes' maximum or Bg: a planted Op(e) with a peak between nodes
F5  defects file: R_NODE values 1000 times too small, right length
F6  join: weights J0 of the two certificates differ (far_box_join ignores J0 in star to star); distance too large (control); rho gap at 1/173 (control); rho_new = rho_old (positive control)
F7  size of Bg: the ratio sup over the ellipse / node maximum that H_g would need for a = |1 - X' T|, from the decay of the X' coefficients (0.14 per degree, A_far_box_plan.md section 2; an estimate)
Imports the author's modules read-only; run from solver/inner_conv."""
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
MUT = KW.get("mutate")
ONLY = KW.get("only", "F1,F2,F3,F4,F5,F6,F7").split(",")
_argv = sys.argv; sys.argv = sys.argv[:1]
import far_box_close as fcl  # noqa: E402
import far_box_plan as bp  # noqa: E402
sys.argv = _argv
from flint import arb  # noqa: E402

PY = sys.executable
out = {}


def verdict(name, caught, msg):
    out[name] = dict(caught=bool(caught), msg=msg); print(f"{name}: {'CAUGHT' if caught else 'NOT CAUGHT'}: {msg}", flush=True)


def f1():
    N, K = 13, 4; s = bp.nodes(N); m = lambda t: 0.02 + 0.01 * np.asarray(t); xs = 1 / m(s)
    V = np.polynomial.chebyshev.chebvander(s, N - 1); c = 2.0 / N * (V.T @ xs); c[0] /= 2
    Xp = lambda t: np.polynomial.chebyshev.chebval(t, c[:K]); fine = np.linspace(-1, 1, 20001)
    a_own = float(np.abs(1 - xs * m(s)).max()); a_poly_nodes = float(np.abs(1 - Xp(s) * m(s)).max()); a_true = float(np.abs(1 - Xp(fine) * m(fine)).max())
    most = a_own if MUT != "nofault" else a_poly_nodes
    v = min(bp.box_from_nodes(max(most, 1e-300), 0.0, d, N, 50 * max(most, 1e-300), 7.0) for d in range(1, N))
    verdict("F1", v >= a_true, f"a at the nodes with the node's own inverse {a_own:.1e}, with the K = {K} polynomial {a_poly_nodes:.3f}; sup step gives {v:.3e}, true sup of |1 - X'(s) m(s)| {a_true:.3f}")


def f2():
    N = 13; s = bp.nodes(N); s0 = float((s[5] + s[6]) / 2); dl = 0.01; f = lambda t: 1 / (1 + ((np.asarray(t) - s0) / dl) ** 2)
    fine = np.linspace(-1, 1, 200001); true = float(f(fine).max()); most = float(f(s).max()); fcl.BG = 20.0; fcl.RHOG = 7.0
    v = fcl.ell_g(most, None, N)[0] if MUT != "nofault" else fcl.ell_g(true, None, N)[0]
    verdict("F2", v >= true, f"bump between nodes: true sup {true:.3f}, node max {most:.3f}; sup step with B = 20 x node maximum on rho 7 gives {v:.3f}")


def f3():
    rows = []; bad = 0
    for dag, lam_fix in ((0.5, None), (0.2, None), (8.9e7, None), (3.0, None)):
        for (a, bN, c, dN, k0) in ((0.1, 0.1, 0.1, 0.1, 1e3), (0.05, 0.3, 0.2, 0.2, 1e2), (0.3, 0.1, 0.05, 0.05, 1e4)):
            b, d = bN, dN; xf, rest = 1e-6, 1e-6; q = dict(a=a, adag=dag, bN=bN, bQ=0.0, c=c, dN=dN, d2=0.0, dH=0.0, kz2=k0)
            t = fcl.closing(q, lambda lam, Z, C: fcl.up(max(xf, float(lam) * rest)))
            if t is None: continue
            lo, hi = 0.0, 1e12
            while hi - lo > 1e-3 * hi:
                mid = (lo + hi) / 2; lo, hi = (mid, hi) if fcl.maj_converges(a, dag, b, c, d, xf, rest, k0, mid) else (lo, mid)
            m = t["margin"] * (1.0 if MUT != "nofault" else 1.0); rows.append((dag, t["lam"], m, lo)); bad += m > lo * (1 + 1e-3)
    verdict("F3", bad == 0, f"{len(rows)} planted constant sets with a_dag from 0.2 to 9e7 (lambda {min(r[1] for r in rows):.2f} to {max(r[1] for r in rows):.2f}): margin above the majorant's defect factor in {bad}; largest margin/t* {max(r[2] / r[3] for r in rows):.3f}")


def f4():
    N = 13; s = bp.nodes(N); s0 = float((s[4] + s[5]) / 2); op = lambda t: 0.1 + 5.0 / (1 + ((np.asarray(t) - s0) / 0.01) ** 2)
    fine = np.linspace(-1, 1, 200001); true = float(op(fine).max()); most = float(op(s).max()); fcl.BG = 3.0; fcl.RHOG = 7.0
    v = fcl.ell_g(most, None, N)[0]
    verdict("F4", v >= true, f"Op(e) with a peak between nodes: true sup {true:.3f}, node max {most:.3f}, ell_g with Bg 3 gives {v:.3f} (the code's route for kz2, dH, bQ; the corner route needs H2, not tested in a run)")


def f5():
    xf, rest = 1.9e-16, 3.43e-16; q = dict(a=0.01, adag=2.0e7, bN=0.46, bQ=1.5, c=0.069, dN=0.40, d2=0.094, dH=0.55, kz2=5500.0); N, Kc = 41, 8
    nB = np.array([1e-4 * 0.01 ** k for k in range(200)]); nF = nB * 0.3
    good = fcl.closing(q, fcl.BoxR(nB, nF, Kc, N, xf, rest, q["a"])); bad = fcl.closing(q, fcl.BoxR(nB, nF, Kc, N, xf * 1e-3, rest * 1e-3, q["a"]))
    verdict("F5", False, f"far_box_close.box reads --defects as json.load and checks only len == N (lines 'dd = json.load'): R_NODE 1000 times too small changes the margin from {good['margin']:.3g} to {bad['margin']:.3g} and is accepted (no hash, no node e)")


def f6():
    spec = dict(ends=[dict(label="1/98", old=dict(kind="star", rho="1/25", r=2.32e-15, lam=0.8, J=90, M=33, J0=45), new=dict(kind="star", rho="1/25", r=5e-15, lam=0.8, J=90, M=29, J0=90), dist_old=1e-15, dist_new=1e-15)])
    p = os.path.join(KW.get("tmp", "/tmp"), "r2_join_spec.json"); json.dump(spec, open(p, "w")); r = subprocess.run([PY, os.path.join(HERE, "far_box_join.py"), "join", p], capture_output=True, text=True, cwd=HERE)
    print(r.stdout.strip().splitlines()[-2][:200] if r.stdout.strip() else r.stderr[-200:])
    verdict("F6a", r.returncode != 0, f"join at 1/98 with J0 45 against J0 90 (weights differ by up to 4x): exit {r.returncode}")
    spec["ends"][0]["dist_old"] = spec["ends"][0]["dist_new"] = 3e-15; json.dump(spec, open(p, "w")); r = subprocess.run([PY, os.path.join(HERE, "far_box_join.py"), "join", p], capture_output=True, text=True, cwd=HERE)
    verdict("F6b", r.returncode != 0, f"control, centres 3e-15 apart: exit {r.returncode}")
    spec = dict(ends=[dict(label="1/173", old=dict(kind="l1", rho="41/1024", r=6.03e-13), new=dict(kind="star", rho="1/25", r=5e-15, lam=0.8, J=90, M=29), dist_old=0.0)]); json.dump(spec, open(p, "w"))
    r = subprocess.run([PY, os.path.join(HERE, "far_box_join.py"), "join", p], capture_output=True, text=True, cwd=HERE); verdict("F6c", r.returncode != 0, f"join at 1/173, rho_new 1/25 against rho_old 41/1024, distance 0: exit {r.returncode}")
    spec["ends"][0]["new"]["rho"] = "41/1024"; json.dump(spec, open(p, "w")); r = subprocess.run([PY, os.path.join(HERE, "far_box_join.py"), "join", p], capture_output=True, text=True, cwd=HERE)
    verdict("F6d", r.returncode == 0, f"positive control, rho_new = 41/1024 (what a join needs), distance 0: exit {r.returncode}, lines: {r.stdout.strip().splitlines()[0][:160] if r.stdout.strip() else ''}")


def f7():
    ea, eb = 1 / 173, 1 / 98; t_ = (ea + eb) / (eb - ea); rho = 0.97 * (t_ + np.sqrt(t_ * t_ - 4)) / 2; K, N = 12, 41; q = 0.14; adag = 8.9e7
    tk = np.array([(rho ** k + rho ** -k) / 2 for k in range(K)]); Xell = adag * float(np.sum(q ** np.arange(K) * tk)); Ba = 1 + Xell * 2.0; most = 0.01
    rows = []
    for d in range(1, N):
        eps = 2 * Ba * rho ** (-float(d)) / (rho - 1)
        if eps < 1e-3 * most: rows.append(d); break
    d = rows[0]; verdict("F7", False, f"rho_g {rho:.2f} (far_box_close's rule), K {K}: sup of |X'| on the ellipse ~ {Xell:.2e} (a_dag x {Xell / adag:.2f}), B for a ~ {Ba:.2e} = {Ba / most:.1e} x the node maximum 0.01 (the Bg that H_g would need; one --Bg serves all quantities); eps < 1e-5 needs d {d}, factor {1 / np.cos(np.pi * d / (2 * N)):.3f} at N 41 (estimate from the plan's decay 0.14)")


if __name__ == "__main__":
    for name, fn in (("F1", f1), ("F2", f2), ("F3", f3), ("F4", f4), ("F5", f5), ("F6", f6), ("F7", f7)):
        if name in ONLY: fn()
    if "out" in KW: json.dump(out, open(KW["out"], "w"), indent=1)
    sys.exit(0)
