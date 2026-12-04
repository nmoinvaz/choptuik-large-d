#!/usr/bin/env python3
"""Planted truth for NK.newton's floor rule (#1098, the D 100000 tail's outer 0: 110212 of 197364 s went to inner it 2,
a step rejected at |F| 8e-40 and solved again with the central difference, which returned the same step to 1e-11).

A stub NK (no kernel, no Jacobian): the state is [t, Delta] in eight parts, F = |t| / 2, and each solve is scripted.

  a. floor: it 0 takes t from 3.2e-9 to 2.5e-18 (F 1.6e-9 -> 1.25e-18), it 1 to 1.6e-39 (F 8e-40, |dz| 2.5e-18), and the step
     of it 2 is the floor's noise, |dz| 3.3e-13, rejected at every lam of the halvings, forward or central alike (the
     logs of D 10000, 32000, 50000 and 100000). Pass: three solves (no solve again), the last record rejected with floor
     set, the loop not converged, the central difference on for the later solves, one escalate record that says floor.
  b. product error: the first step is rejected with the forward difference (the stub returns 1e-3, and F grows) and exact with
     the central one. Pass: the retry still happens (two solves of it 0), it is accepted and the solve converges.
  c. smaller than the step before: it 1 is rejected by the forward product with |dz| 1e-12, below it 0's 3.2e-9 (a
     Newton step falls with F, so this is not the floor's noise). Pass: the retry still happens and converges.

    python3 form_s_nk_floor_test.py [--mutate=none|retry|never] [--nk_dir=DIR]

--mutate retry: floor_stop off, the rule before #1098 (a must fail: four solves); never: no escalation at all (b must
fail); --nk_dir=DIR: import form_s_nk from DIR (the unfixed file from git, which has no floor_stop: a must fail).
Exit 1 when a check fails (with a --mutate: the control fires), 0 when all pass.
"""
import inspect
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
args = sys.argv[1:]
opt = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), "1") for a in args)
# options take their value after "=": a value after a space would leave nk_dir at "1" and test the fixed file, so the
# control would pass without having run
if any(not a.startswith("--") for a in args) or set(opt) - {"mutate", "nk_dir"}:
    raise SystemExit(f"usage: --mutate=none|retry|never --nk_dir=DIR (got {args})")
if "nk_dir" in opt:
    sys.path.insert(0, os.path.abspath(opt["nk_dir"]))
sys.path.insert(1, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
import form_s_nk  # noqa: E402
from form_s_nk import NK  # noqa: E402

if "nk_dir" in opt and os.path.dirname(os.path.abspath(form_s_nk.__file__)) != os.path.abspath(opt["nk_dir"]):
    raise SystemExit(f"--nk_dir={opt['nk_dir']}: form_s_nk came from {form_s_nk.__file__}, not from that directory")

mutate = opt.get("mutate", "none")
if mutate not in ("none", "retry", "never"):
    raise SystemExit(f"--mutate {mutate}: none, retry or never")
L = 2


def split8(x):
    """an mpf as eight non-overlapping doubles summing to it"""
    out = []
    with mp.workprec(700):
        x = mp.mpf(x)
        for _ in range(8):
            f = float(x)
            out.append(f)
            x -= mp.mpf(f)
    return out


def state(t, delta=1.0):
    """[t, Delta] in eight parts"""
    parts = split8(t)
    z = [np.array([p, 0.0]) for p in parts]
    z[0][1] = delta
    return tuple(z)


def tval(z):
    with mp.workprec(700):
        return mp.fsum(mp.mpf(float(p[0])) for p in z)


def step(z, t_target):
    """the octo-double step from z to t = t_target (Delta unchanged)"""
    with mp.workprec(700):
        parts = split8(mp.mpf(t_target) - tval(z))
    return tuple(np.array([p, 0.0]) for p in parts)


class Stub:
    """F(z) = |t| / 2 in octo-double's leading part"""

    def __init__(self):
        self.n = 0

    def residual_s(self, parts):
        self.n += 1
        t = tval(parts)
        F = np.zeros(L)
        F[0] = float(abs(t) / 2)
        return [F] + [np.zeros(L) for _ in range(7)]


class StubNK(NK):
    def __init__(self, script, floor_stop):
        kw = {"floor_stop": floor_stop} if "floor_stop" in inspect.signature(NK.__init__).parameters else {}
        super().__init__(None, dict(M=1, D_str="1", nodes=[0.0], kc=1, ks=1), verbose=False, **kw)
        self.script, self.calls, self.events = script, [], []
        if mutate == "never":
            self.central = True  # the escalation is off: its break test needs only this

    def _rec(self, rec):
        self.events.append(rec)

    def solve(self, s, z8, F8, eta, kf, tag, step_tol=1e-12):
        self.calls.append((tag, self.central))
        info = dict(products=1, res=[1e-30], changes=[1e-30], converged=True, refreshed=False, jvp_resid=1, t_jvp=0.0,
                    t_pc=0.0, jvp="Stub", n_lo=0)
        return self.script(self, z8), info


def script_floor(nk, z8):
    t = float(tval(z8))
    if t > 1e-9:
        return step(z8, 2.5e-18)
    if t > 1e-30:
        return step(z8, 1.6e-39)
    return (np.array([3.3e-13, 0.0]),) + tuple(np.zeros(L) for _ in range(7))


def script_product(nk, z8):
    if not nk.central:
        return (np.array([1e-3, 0.0]),) + tuple(np.zeros(L) for _ in range(7))
    return step(z8, 1e-60)


def script_small(nk, z8):
    t = float(tval(z8))
    if t > 1e-9:
        return step(z8, 2.5e-18)
    if not nk.central:
        return (np.array([1e-12, 0.0]),) + tuple(np.zeros(L) for _ in range(7))
    return step(z8, 1e-60)


def run(script, t0):
    nk = StubNK(script, floor_stop=mutate != "retry")
    z, conv, recs = nk.newton(Stub(), state(t0), 1e-48, 6, 6, 11, "stub inner")
    return nk, z, conv, recs


bad = []


def check(ok, what):
    print(f"  {'ok  ' if ok else 'FAIL'} {what}")
    if not ok:
        bad.append(what)


print(f"form_s_nk_floor_test: NK from {form_s_nk.__file__}, mutate {mutate}, floor_stop "
      f"{'present' if 'floor_stop' in inspect.signature(NK.__init__).parameters else 'absent (the unfixed file)'}")
print("a. the step after the floor is rejected")
nk, z, conv, recs = run(script_floor, 3.2e-9)
Fs = [r["F"] for r in recs]
print(f"     F per iteration {['%.2e' % x for x in Fs]}, F_new {recs[-1]['F_new']:.2e}, solves {len(nk.calls)} "
      f"{[c for c in nk.calls]}")
check(len(recs) == 3 and [r["accepted"] for r in recs] == [True, True, False], "three iterations, the last rejected")
check(abs(recs[1]["F_new"] / 8e-40 - 1) < 1e-6, "the loop stops at F 8e-40, not above it")
check(len(nk.calls) == 3, f"three solves, the rejected step is not solved again (got {len(nk.calls)})")
check(bool(recs[-1].get("floor")) and not conv, "the last record has floor set and the solve is not converged")
check(nk.central and sum(1 for e in nk.events if e["event"] == "escalate") == 1, "the central difference is on for the later solves, one record")
check(any("floor" in e.get("why", "") for e in nk.events), "the escalate record says floor")

print("b. the first step is rejected by a forward product's error")
nk, z, conv, recs = run(script_product, 3.2e-9)
print(f"     solves {nk.calls}, iterations {len(recs)}, converged {conv}")
check(len(nk.calls) >= 2 and nk.calls[0] == ("stub inner it 0", False) and nk.calls[1] == ("stub inner it 0", True),
      "it 0 is solved again with the central difference")
check(conv and recs[0]["accepted"], "the retried step is accepted and the solve converges")

print("c. the rejected step is smaller than the step before")
nk, z, conv, recs = run(script_small, 3.2e-9)
print(f"     solves {nk.calls}, iterations {len(recs)}, converged {conv}")
check(len(nk.calls) >= 3 and nk.calls[1][1] is False and nk.calls[2] == ("stub inner it 1", True), "it 1 is solved again with the central difference")
check(conv and recs[-1]["accepted"], "the retried step is accepted and the solve converges")

print("PASS" if not bad else f"FAIL: {len(bad)} check(s) failed{' (the control fires)' if mutate != 'none' or 'nk_dir' in opt else ''}")
sys.exit(1 if bad else 0)
