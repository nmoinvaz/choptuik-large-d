#!/usr/bin/env python3
"""conv_walk.py: walk a conv_v.py state from its D to D = infinity (e = 1/(D - 2) = 0) at fixed M, J and a (#361, #1326).

Each point is a Newton solve from the state before it, or from the line through the two before it in e. A point is taken only when |R| < --tol,
tested here, since conv_v.newton returns once its step in omega is small. The step in e doubles after an easy point (the predictor missed by less than --easy, relative to the largest entry of the state)
and halves after a failure; the walk lands on every --stops D. Each accepted state goes to DIR/D<D>.npz and one line to DIR/walk.csv.

    conv_walk.py STATE.npz DIR [--stops=D,D,...] [--tol=1e-10] [--easy=1e-3] [--first=0.25] [--M=M] [--J=J] [--mutate=planted|dropR]
        --M, --J: cut the state down to this M and J first (a lift, then Newton)
        --mutate=planted: the predictor is moved by 1e-3 before Newton, so the first tries fail and the step shrinks; the walk must reach the same Delta
        --mutate=dropR: the |R| test is skipped, so a point that did not converge is written; its |R| column shows it
Uses numpy only."""
import csv
import os
import sys
import time

import numpy as np

from conv_v import ConvV, newton


def solve(q, x, mutate=None):
    x, r, st = newton(q, x, it=25); r = np.linalg.norm(q.res(x)); return x, r


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    z = np.load(a[0]); M, J, A = int(z["M"]), int(z["J"]), float(z["a"]); e0 = float(z["e"]); x0 = z["x"]; out = a[1]; os.makedirs(out, exist_ok=True)
    if "M" in kw or "J" in kw:
        t = ConvV(M, J, A, e0); M, J = int(kw.get("M", M)), int(kw.get("J", J)); q = ConvV(M, J, A, e0); x0, r = solve(q, q.lift(t, x0)); print(f"cut to M {M} J {J}: |R| {r:.1e}", flush=True)
    tol, easy, mut = float(kw.get("tol", 1e-10)), float(kw.get("easy", 1e-3)), kw.get("mutate")
    stops = sorted([1 / (float(v) - 2) for v in kw.get("stops", "").split(",") if v and 1 / (float(v) - 2) < e0 - 1e-15], reverse=True) + [0.0]
    path = os.path.join(out, "walk.csv"); new = not os.path.exists(path); f = open(path, "a", newline=""); wr = csv.writer(f)
    if new: wr.writerow(["D", "e", "M", "J", "a", "R", "Delta", "A", "w_over_winf", "step_e", "seconds"])
    hist = [(e0, x0)]; e = e0; h = float(kw.get("first", 0.25)) * e0
    while stops:
        goal = stops[0]; en = max(e - h, goal); t0 = time.time(); q = ConvV(M, J, A, en)
        if len(hist) > 1: (ea, xa), (eb, xb) = hist[-2], hist[-1]; xp = xb + (xb - xa) * (en - eb) / (eb - ea)
        else: xp = hist[-1][1]
        if mut == "planted": xp = xp + 1e-3 * np.random.default_rng(0).standard_normal(len(xp))
        xn, r = solve(q, xp)
        bad = r > tol and mut != "dropR"
        if bad:
            h /= 2; print(f"  e {en:.3e}: |R| {r:.1e} above {tol:g}, step in e halved to {h:.2e}", flush=True)
            if h < 1e-9 * e0: print("step too small"); sys.exit(1)
            continue
        miss = np.abs(xn - xp).max() / np.abs(xn).max(); rep = q.report(xn); D = np.inf if en == 0 else 2 + 1 / en
        wr.writerow([f"{D:.10g}", f"{en:.10e}", M, J, A, f"{r:.1e}", f"{rep['Delta']:.12f}", f"{rep['A']:.9f}", f"{rep['w']:.9f}", f"{e - en:.3e}", f"{time.time() - t0:.0f}"]); f.flush()
        np.savez(os.path.join(out, f"D{D:.10g}.npz"), M=M, J=J, a=A, e=en, x=xn, D=D)
        print(f"D {D:.8g} e {en:.4e}: |R| {r:.1e}  Delta {rep['Delta']:.10f}  A {rep['A']:.7f}  w/w_inf {rep['w']:.6f}  predictor missed by {miss:.1e} (relative)  {time.time() - t0:.0f} s", flush=True)
        hist.append((en, xn)); e = en
        if en == goal: stops.pop(0)
        if miss < easy: h *= 2
    f.close()


if __name__ == "__main__": main()
