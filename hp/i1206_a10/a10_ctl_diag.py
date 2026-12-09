#!/usr/bin/env python3
"""#1206 A10, UNREGISTERED diagnostic of the control that did not fire: P on plants with a singularity nearer the interval.

Uses a10_plants' machinery (same rows, sigma, seeds, K 48/56, same hit rule), only the added term differs. Not part of the registered
plants; the output (a10/ctl_diag/) is for the report to t5. Plants (term eps_at_100 at D 100):
    B3    eps sqrt(D - 3)                 branch at the map's end D = 3 (x = 1)
    B3m   eps sqrt(D - 2.9)               branch just below it
    PD    eps Re[1/(D - 3.5 - 0.5i)]      pole near the end (rho 1.24)
    PN    eps Re[1/(D - 3.02 - 0.02i)]    pole closer (rho smaller)
    python3 a10_ctl_diag.py [--procs 18] [--forms P,R2]
"""
import json
import os
import sys
import multiprocessing as mp

from flint import arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import a10_plants as A  # noqa: E402
from a10lib import R  # noqa: E402

KINDS = {"B3": ("sqrt", 3.0), "B3m": ("sqrt", 2.9), "PD": ("pole", (3.5, 0.5)), "PN": ("pole", (3.02, 0.02))}
EPS100 = (1e-14, 1e-10)
SWEEP = (1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2)


TRUTH0 = A.truth


def truth(kind, eps_at_100, rr, Trow):
    if kind in ("T1", "T2", "T3"):
        return TRUTH0(kind, eps_at_100, rr, Trow)
    ctx.prec = A.BITS
    v = sum((ck * t for ck, t in zip(A.G["c56"], Trow)), arb(0))
    if kind == "T1":
        return v
    D = R.dexact(rr)
    ctx.prec = A.BITS
    typ, par = KINDS[kind]
    if typ == "sqrt":
        eps = arb(str(eps_at_100)) / (arb(100) - arb(str(par))).sqrt()
        return v + eps * (D - arb(str(par))).sqrt()
    a, b = arb(str(par[0])), arb(str(par[1]))
    d100 = (arb(100) - a) ** 2 + b * b
    eps = arb(str(eps_at_100)) * d100 / (arb(100) - a)
    return v + eps * (D - a) / ((D - a) ** 2 + b * b)


def init():
    A.init()
    A.truth = truth


def main():
    arg = lambda k, d: sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d  # noqa: E731
    forms = arg("--forms", "P").split(",")
    out = os.path.join(HERE, "..", "a10", "ctl_sweep" if "--sweep" in sys.argv else "ctl_diag")
    os.makedirs(out, exist_ok=True)
    jobs = []
    sweep = "--sweep" in sys.argv                      # the registered T2 and T3 at larger amplitudes, P only
    for kind in (("T2", "T3") if sweep else KINDS):
        for eps in (SWEEP if sweep else EPS100):
            for seed in (1, 2, 3):
                for form in forms:
                    A.PLANTS[f"{kind}@{eps:g}"] = (kind, eps)
                    jobs.append((f"{kind}@{eps:g}", seed, form, 1.0))
    todo = [j for j in jobs if not os.path.exists(os.path.join(out, f"{j[0]}_{j[1]}_{j[2]}.json"))]
    with mp.get_context("spawn").Pool(min(int(arg("--procs", 18)), len(todo)), initializer=init_with, initargs=(list(A.PLANTS.items()),)) as pool:
        for o in pool.imap_unordered(A.run_task, todo):
            json.dump(o, open(os.path.join(out, f"{o['plant']}_{o['seed']}_{o['form']}.json"), "w"))
            print(o["plant"], o["seed"], o["form"], f"{o['seconds']:.0f} s", flush=True)


def init_with(plants):
    A.PLANTS.update(dict(plants))
    init()


if __name__ == "__main__":
    main()
