#!/usr/bin/env python3
"""weak2.py: a root of the series system of conv_v.py when two singular values of its Jacobian are tiny, where Newton and least squares stall away from the root (#1326).

    weak2.py solve STATE.npz [--lift=M:J] [--D=D] [--a=A] [--shift=T1,T2] [--out=FILE.npz] [--it=60] [--delta=0.1] [--k=2]
    weak2.py check DIR [--mutate=noouter]
    weak2.py jstep STATE.npz...
    weak2.py table OUT.csv DIR

The method is the reduction of Lyapunov and Schmidt, solved by bordering [1]. D holds the column norms of the Jacobian at the start z0, and U, V the left and right
singular vectors of the two smallest singular values of the column-scaled Jacobian there. R(z) = U g with V^T D (z - z0) = t is a regular system for z and g at each pair t.
Newton's method with a trust radius then solves g(t) = 0 in the two numbers t.
A state is M, J, a, e = 1/(D - 2) and the unknowns x; --lift, --D and --a start from the state's series at another size, D or a.

check: DIR holds i6_D74_13_100.npz and i7_D74_13_100.npz, the sixth and seventh solutions at D 74 (folder I1326-series-win2 of the raw-data repository, states/plant).
Each start is that state moved by t = (0.2, -0.2), and the solve must bring |R| below 1e-12 and Delta back to within 1e-6. --mutate=noouter: the two numbers are never
solved for, so the check must fail.

jstep: for each state, the change of Delta by one Newton step at J + 20 from the state padded with zeros, a linear estimate of what the cut in J costs. A state can have
|R| 1e-13 and be far off in Delta, since two singular values are tiny.

table: one row for each of the sixth, seventh and eighth solutions at D 74 and the seventh at D 66, from the states of DIR (states/table of the same folder). jstep is the
row's own, step_M the largest change of Delta between consecutive M of the ladder, step_a the largest change with a (blank where only a 0.030 was solved). err is the
largest of the three: a spread over sizes and parameters, not a bound. The command:

    python3 weak2.py table data/conv_weak2.csv DIR

[1] H. B. Keller, Lectures on Numerical Methods in Bifurcation Problems, TIFR Lectures 79 (Springer, 1987), section 4.11 and Method III."""
import pathlib
import sys
import numpy as np
from conv_v import ConvV

def solve(s, z0, shift=None, it=60, delta=0.1, tol=1e-13, outer=True, say=lambda *a: None, keep=lambda x: None, k=2):
    """(x, g) from z0 (with shift, from z0 moved by shift along the weak directions); k of them are bordered, 2 unless the third is weak too"""
    N = len(z0); R, Jm = s.res(z0, True); D = np.linalg.norm(Jm, axis=0); D = np.maximum(D, 1e-8 * D.max())
    Us, sv, Vt = np.linalg.svd(Jm / D); U, V = Us[:, -k:].copy(), Vt[-k:].T.copy(); del Us, Vt
    say(f"|R| {np.linalg.norm(R):.2e}  two smallest singular values {sv[-1]:.2e} {sv[-2]:.2e}, the next {sv[-3]:.2e}")
    def bordered(x):
        H = np.zeros((N + k, N + k)); H[:N, :N] = s.res(x, True)[1] / D; H[:N, N:] = -U; H[N:, :N] = V.T; return np.linalg.inv(H)
    def miss(x, g, t): return np.concatenate([s.res(x) - U @ g, V.T @ (D * (x - z0)) - t])
    def inner(t, x, g, Hi):
        """Newton on the regular system at one t, with the inverse kept while it still cuts the miss"""
        F = miss(x, g, t); n = np.linalg.norm(F); fresh = False
        for _ in range(40):
            if n < 3e-14: break
            d = -Hi @ F; lam = 1.0
            while True:
                y, h = x + lam * d[:N] / D, g + lam * d[N:]; G = miss(y, h, t); m = np.linalg.norm(G)
                if m < n or lam < 1 / 16: break
                lam /= 2
            if not m < n:
                if fresh or n < 2e-13: break
                Hi = bordered(x); fresh = True; continue
            slow = m > 0.3 * n; x, g, F, n = y, h, G, m; fresh = False
            if slow and n > 2e-13: Hi = bordered(x); fresh = True
        return x, g, n, Hi
    t = np.zeros(k) if shift is None else np.asarray(shift, float); x, g, n, Hi = inner(t, z0 + V @ t / D, U.T @ R, bordered(z0)); Hi = bordered(x)
    say(f"start: |g| {np.linalg.norm(g):.3e}, miss of the regular system {n:.1e}", x)
    for i in range(it if outer else 0):
        if np.linalg.norm(g) < tol: break
        Mg = Hi[N:, N:]; dt = -np.linalg.solve(Mg, g); want = np.linalg.norm(dt)
        if want > delta: dt *= delta / want
        y, h, m, _ = inner(t + dt, x + Hi[:N, N:] @ dt / D, g + Mg @ dt, Hi)
        if m < 1e-12 and np.linalg.norm(h) < np.linalg.norm(g):
            linear = np.linalg.norm(h - g - Mg @ dt) < 0.25 * np.linalg.norm(Mg @ dt)          # widen the radius only where g moved as its derivative said
            t, x, g = t + dt, y, h; Hi = bordered(x); keep(x); say(f"it {i}: |g| {np.linalg.norm(g):.3e}, step {np.linalg.norm(dt):.2e}", x); delta = delta * 2 if linear else delta
        else:
            delta = min(delta, np.linalg.norm(dt)) / 4; say(f"it {i}: refused, miss {m:.1e}, |g| {np.linalg.norm(h):.3e}")
            if delta < 1e-9: break
    return x, g

def jstep(s, x, more=20):
    """the change of Delta by one Newton step at J + more from x padded with zeros"""
    b = ConvV(s.M, s.J + more, s.a, s.e); y = b.lift(s, x); R, Jm = b.res(y, True)
    return 2 * np.pi / (y[b.n] + np.linalg.solve(Jm, -R)[b.n]) - 2 * np.pi / x[s.n]

def load(path):
    z = np.load(path); return ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])), z["x"]

def line(s, x):
    Y = s.unpack(x)[0][0, s.o[s.p]]; h = s.report(x)
    return f"|R| {np.linalg.norm(s.res(x)):.2e}  Delta {h['Delta']:.10f}  A {abs(Y[0]):.7f}  h3/A {abs(Y[1] / Y[0]):.4f}  omega {x[s.n]:.9f}"

# (solution, D): the row's state, the M ladder, and the states at another a, each with the a 0.030 state it is compared with, and how the solution was first reached
A74 = (("17_130_a025", "17_130"), ("17_130_a033", "17_130"))
ROWS = {(6, 74): ("25_130", ("17_130", "21_130", "25_130"), A74, "deflated Newton from a blend of lower solutions"),
        (7, 74): ("25_130", ("17_130", "21_130", "25_130"), A74, "continued in D from its D 66 state"),
        (8, 74): ("25_150", ("17_130", "21_130", "25_130"), (("17_160_a025", "17_150"), ("17_130_a033", "17_150")),
                  "blend of solutions 3 to 7; again from a blend of 5 to 7, which reaches it at M 21"),
        (7, 66): ("37_140", ("29_130", "33_130", "37_130"), (), "fields of a full solve; again from a blend of solutions 3 to 6")}

def table(out, d):
    rows = ["D,solution,a,M,J,Delta,A,omega,h3_over_A,R,jstep,step_M,step_a,err,grade,start"]
    for (n, D), (row, ladder, others, start) in ROWS.items():
        def get(name):
            s, x = load(f"{d}/i{n}_D{D}_{name}.npz"); R = np.linalg.norm(s.res(x)); assert R < 1e-12 and abs(2 + 1 / s.e - D) < 1e-9, (n, D, name, R)
            return s, x, R, s.report(x)["Delta"]
        step_m = max(abs(np.diff([get(name)[3] for name in ladder]))); step_a = max((abs(get(other)[3] - get(base)[3]) for other, base in others), default=None)
        s, x, R, Delta = get(row); step_j = jstep(s, x); Y = s.unpack(x)[0][0, s.o[s.p]]
        rows.append(f"{D},{n},{s.a},{s.M},{s.J},{Delta:.10f},{abs(Y[0]):.7f},{x[s.n]:.9f},{abs(Y[1] / Y[0]):.5f},{R:.1e},{step_j:+.1e},{step_m:.1e},"
                    f"{'' if step_a is None else f'{step_a:.1e}'},{max(step_m, abs(step_j), step_a or 0):.1e},\"series, preliminary\",\"{start}\"")
        print(rows[-1], flush=True)
    pathlib.Path(out).write_bytes(("\r\n".join(rows) + "\r\n").encode()); return 0

def main(argv):
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in argv if v.startswith("--")); a = [v for v in argv if not v.startswith("--")]
    if a[0] == "table": return table(a[1], a[2])
    if a[0] == "jstep":
        for p in a[1:]:
            s, x = load(p); h = s.report(x)
            print(f"{p}: M {s.M} J {s.J} a {s.a} {line(s, x)}  radius {h['radius']:.4f}  tail_j {h['tail_j']:.1e}  tail_mu {h['tail_mu']:.1e}  step of Delta at J + 20 {jstep(s, x):+.2e}", flush=True)
        return 0
    if a[0] == "check":
        bad = 0
        for n in (6, 7):
            s, z0 = load(f"{a[1]}/i{n}_D74_13_100.npz"); want = s.report(z0)["Delta"]; print(f"solution {n}, planted: {line(s, z0)}", flush=True)
            x, g = solve(s, z0, (0.2, -0.2), outer=kw.get("mutate") != "noouter")
            off = abs(s.report(x)["Delta"] - want); ok = np.linalg.norm(s.res(x)) < 1e-12 and off < 1e-6; bad += not ok
            print(f"solution {n}, from two weak steps away: {line(s, x)}; off the planted Delta by {off:.1e}: {'PASS' if ok else 'FAIL'}", flush=True)
        return 1 if bad else 0
    s, z0 = load(a[1])
    if "lift" in kw or "D" in kw or "a" in kw:
        old = s; M, J = (int(v) for v in kw["lift"].split(":")) if "lift" in kw else (old.M, old.J)
        s = ConvV(M, J, float(kw.get("a", old.a)), 1 / (float(kw["D"]) - 2) if "D" in kw else old.e); z0 = s.lift(old, z0)
    say = lambda text, x=None: print(text if x is None else f"{text}; {line(s, x)}", flush=True)
    keep = (lambda x: np.savez(kw["out"], M=s.M, J=s.J, a=s.a, e=s.e, x=x)) if "out" in kw else (lambda x: None)
    x, g = solve(s, z0, [float(v) for v in kw["shift"].split(",")] if "shift" in kw else None, int(kw.get("it", 60)), float(kw.get("delta", 0.1)), say=say, keep=keep, k=int(kw.get("k", 2)))
    keep(x); say("end", x); return 0 if np.linalg.norm(s.res(x)) < 1e-12 else 1

if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
