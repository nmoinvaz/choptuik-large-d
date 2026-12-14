#!/usr/bin/env python3
"""Check of pilot.chord_after, the chord steps the pilot takes after a Newton call (--chord_from), on test_chord.py's
small case: the converged M = 48 state at D 4 (hp/data/lowD_states/lowD_D4.0000_M48.npz) perturbed as there (Delta +
1e-6, every unknown + 1e-8 N(0, 1), seed 1), solved by Newton calls of driver.newton_solve (jac f64, one iteration
each) until max |F| < 1e-28, twice: without chord steps (the reference), and with chord_after after every call.

Pass, written before the first run:
  1. both converge, and the chord run's Delta equals the reference's to 1e-26 relative;
  2. the chord run makes fewer Newton calls than the reference, and at least one chord phase took a step;
  3. every taken chord step at most halved max |F| (the record's chord_F, from the |F| before the phase), and the
     record's fields are pilot.CHORD_KEYS and dz;
  4. with chord_mutate 1 (the step's sign flipped) chord_after returns no step and the state bit for bit unchanged;
  5. after a damped call (lam 0.5 in its record) chord_after returns no step without a chord evaluation.
A chord evaluation that raises leaves chord_after's state as given (the guard control's uphill steps reach a NaN pivot,
so that run takes no chord step and fails check 2).
--mutate=guard runs the chord run with chord_mutate 2 (flipped and taken without the halving test): it must fail (exit 1).

    cd hp && python3 i1153/chord_after_check.py [--threads 1] [--mutate=guard]

Seconds at one thread."""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))

import numpy as np  # noqa: E402
from hpkernel.driver import load, newton_solve  # noqa: E402
import lowD_dd  # noqa: E402
import pilot  # noqa: E402

TOL = 1e-28


def maxF(s, zh, zl):
    fh, fl = s.residual(zh, zl)
    return float(np.abs(np.asarray(fh) + np.asarray(fl)).max())


class Counting:
    """the solver, with its chord evaluations counted"""
    def __init__(self, s):
        self.s, self.chords = s, 0

    def __getattr__(self, name):
        return getattr(self.s, name)

    def chord(self, *a, **k):
        self.chords += 1
        return self.s.chord(*a, **k)


def solve(s, zh, zl, chord_from, chord_mutate, log, it_max=20):
    calls, phases, F = 0, [], maxF(s, zh, zl)
    while F >= TOL and calls < it_max:
        zh, zl, h = newton_solve(s, zh, zl, tol=TOL, it_max=1, verbose=False, jac="f64")
        calls += 1
        rec = h[-1] if h else {}
        F = maxF(s, zh, zl)
        if chord_from and F < chord_from and F >= TOL:
            F0 = F
            zh, zl, st = pilot.chord_after(s, zh, zl, rec, TOL, chord_from, 20, log, chord_mutate)
            if st is not None:
                phases.append((F0, st))
                F = maxF(s, zh, zl)
        if "lam" not in rec and "failed" in rec:
            break
    return F < TOL, zh, zl, calls, phases


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--mutate", choices=("none", "guard"), default="none")
    a = ap.parse_args()
    zh0, zl0, meta = load(os.path.join(os.path.dirname(HERE), "data", "lowD_states", "lowD_D4.0000_M48.npz"))
    zh0 = zh0 + 1e-8 * np.random.default_rng(1).standard_normal(len(zh0))
    zh0[-1] += 1e-6
    s = Counting(lowD_dd.make_solver(4.0, meta["M"], nodes=list(meta["nodes"]), kt=meta["kt"], kc=meta["kc"], ks=meta["ks"],
                                     threads=a.threads))
    s.set_segs(s.plan(zh0, zl0, 1e-32, 0.05))
    lines = []
    ok = True

    c1, h1, l1, n1, _ = solve(s, zh0.copy(), zl0.copy(), 0.0, 0, lines.append)
    c2, h2, l2, n2, ph = solve(s, zh0.copy(), zl0.copy(), 1e-8, 2 if a.mutate == "guard" else 0, lines.append)
    D1, D2 = float(h1[-1]) + float(l1[-1]), float(h2[-1]) + float(l2[-1])
    p1 = c1 and c2 and abs(D2 - D1) <= 1e-26 * abs(D1)
    print(f"1. reference converged {c1}, chord run converged {c2}; Delta {D1:.17f} and {D2:.17f}, "
          f"difference {abs(D2 - D1):.1e} (bar 1e-26 relative): {'pass' if p1 else 'FAIL'}")
    taken = sum(st["chords"] for _, st in ph)
    p2 = n2 < n1 and taken >= 1
    print(f"2. Newton calls {n1} without and {n2} with chord steps; {len(ph)} phases, {taken} chord steps taken: "
          f"{'pass' if p2 else 'FAIL'}")
    halving, keys = True, True
    for F0, st in ph:
        prev = F0
        for f in st["chord_F"]:
            halving &= f <= 0.5 * prev
            prev = f
        keys &= set(st) == set(pilot.CHORD_KEYS) | {"dz"}
        print(f"   phase from |F| {F0:.2e}: " + ", ".join(f"{f:.2e}" for f in st["chord_F"])
              + f" ({st['chord_rejected']} rejected, converged {st['chord_converged']})")
    p3 = halving and keys and len(ph) > 0
    print(f"3. every chord step at most halved |F|: {'yes' if halving else 'NO'}; record fields CHORD_KEYS and dz: "
          f"{'yes' if keys else 'NO'}: {'pass' if p3 else 'FAIL'}")

    zh, zl, h = newton_solve(s, zh0.copy(), zl0.copy(), tol=TOL, it_max=1, verbose=False, jac="f64")
    zh, zl, h = newton_solve(s, zh, zl, tol=TOL, it_max=1, verbose=False, jac="f64")
    rec = h[-1]
    zm, zml, st = pilot.chord_after(s, zh, zl, rec, TOL, 1.0, 20, lines.append, 1)
    p4 = st is None and np.array_equal(zm, zh) and np.array_equal(zml, zl) and rec.get("lam") == 1.0
    print(f"4. sign-flipped chord after a call with lam {rec.get('lam')}: step {'none' if st is None else st}, state "
          f"{'unchanged' if np.array_equal(zm, zh) and np.array_equal(zml, zl) else 'CHANGED'}: {'pass' if p4 else 'FAIL'}")
    before = s.chords
    zd, zdl, st = pilot.chord_after(s, zh, zl, dict(rec, lam=0.5), TOL, 1.0, 20, lines.append, 0)
    p5 = st is None and s.chords == before and np.array_equal(zd, zh)
    print(f"5. after a damped call (lam 0.5): step {'none' if st is None else st}, {s.chords - before} chord evaluations: "
          f"{'pass' if p5 else 'FAIL'}")
    ok = p1 and p2 and p3 and p4 and p5
    print("chord_after_check: " + ("PASS" if ok else "FAIL") + (f" (mutate={a.mutate})" if a.mutate != "none" else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
