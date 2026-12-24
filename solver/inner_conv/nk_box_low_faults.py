#!/usr/bin/env python3
"""nk_box_low_faults.py: planted faults in copies of the cover of nk_box_second.py and of nk_box_low_check.py (review of #361).

A toy cover is built in a temporary folder: two centre files (the same linear family of e, cut in 3 + 3 intervals on
[0, 3/50]) and records that satisfy the radius test.  Each case has a known answer, from the lemma and not from either program:
    base                      the cover holds                                      expect 0
    gap / first / last        a record deleted (middle, first, last)               expect 1
    endpoint                  one end point moved by 1e-12                         expect 1
    sha                       a record of another centre                           expect 1
    radius                    Z2 x 10^3 with the record's verdict left as it was    expect 1
    open                      a record that does not close                         expect 1
    om_fail / om_pass         the right centre moved in omega by rmax - 0.5 rmin / rmax - 1.5 rmin     expect 1 / 0
    y_fail / y_pass           the same in Y(0, 1)                                  expect 1 / 0
The cover of nk_box_second.py (imported from the repository) and ours must give the expected answer on every case.  Then
    nk_box_low_faults.py FAULT        plants FAULT in a copy and runs the cases; exit 1 when the copy differs from the
                                      expected answers on some case (the fault is caught), 0 when it does not
    nk_box_low_faults.py none         the unchanged copy: exit 0
    nk_box_low_faults.py lebesgue [FAULT]   the Lebesgue bound of nk_box_second.py against a fine independent maximum
FAULT is one of the keys of THEIRS or MINE below; MINE are faults in a copy of nk_box_low_check.py.
Needs python-flint and numpy."""
import argparse
import contextlib
import gzip
import hashlib
import importlib.util
import io
import json
import os
import shutil
import sys
import tempfile
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
S = 128

THEIRS = {            # key: (old text, new text) in nk_box_second.py
    "om_dropped": ('+ abs(ends[0][1] - ends[1][1]) / 2.0 ** S * UP', '+ 0.0'),
    "y_dropped": ('dist = float(l1((d[0][None], d[1][None]), 1 << S).sum())', 'dist = 0.0'),
    "rmin_dropped": ('same = dist + r0["rmin"] <= r1["rmax"]', 'same = dist <= r1["rmax"]'),
    "rmin_right": ('same = dist + r0["rmin"] <= r1["rmax"]', 'same = dist + r1["rmin"] <= r1["rmax"]'),
    "rmin_twice": ('same = dist + r0["rmin"] <= r1["rmax"]', 'same = dist + 2 * r0["rmin"] <= r1["rmax"]'),
    "gap_off": ('if a != pos: say(f"gap or overlap', 'if False: say(f"gap or overlap'),
    "top_off": ('if pos != top:', 'if False:'),
    "radius_off": ('if not (r["closes"] and radius_test(r)):', 'if not r["closes"]:'),
    "sha_off": ('if r["centre_sha256"] != h:', 'if False:'),
    "joins_off": ('if not (r0["closes"] and r1["closes"]) or b0 != a1: continue', 'continue'),
}
MISSING = ('say(f"missing {p}"); ok = False; continue', 'continue')
KTH = ('say(f"{p}: its a, b are not the {k}-th of {cut}"); ok = False', 'pass')
MINE = {              # key: list of (old text, new text) in nk_box_low_check.py
    "om_dropped": [('s = s / arb(2) ** B + abs(arb(x0["w"] - x1["w"])) / arb(2) ** B', 's = s / arb(2) ** B')],
    "rmin_dropped": [('good = bool(arb(d) + arb(r0["rmin"]) <= arb(r1["rmax"]))', 'good = bool(arb(d) <= arb(r1["rmax"]))')],
    "rmin_right": [('good = bool(arb(d) + arb(r0["rmin"]) <= arb(r1["rmax"]))', 'good = bool(arb(d) + arb(r1["rmin"]) <= arb(r1["rmax"]))')],
    "gap_off": [MISSING, KTH, ('if a != pos: say(f"gap or overlap at {pos} / {a}"); ok = False', 'pass')],
    "top_off": [MISSING, ('if pos != top: say(f"nothing covers [{pos}, {top}]"); ok = False', 'pass')],
    "radius_off": [('if not good: say(f"[{a}, {b}]: the radius test fails"); ok = False', 'pass')],
    "sha_off": [('if r["centre_sha256"] != cen["sha"]: say(f"{p}: another centre"); ok = False', 'pass')],
}
CASES = ["base", "gap", "first", "last", "endpoint", "sha", "radius", "open", "om_fail", "om_pass", "y_fail", "y_pass"]
EXPECT = {c: 1 for c in CASES}; EXPECT.update(base=0, om_pass=0, y_pass=0)
RMIN, RMAX = 1e-13, 1e-11


def centre_file(path, amin, bmax, c0, c1, y0, y1, w0, w1, extra_w=0, extra_y=0):
    """linear in s: Y(0, +-1) = +-i (y0 + y1 s), omega = w0 + w1 s, all integers on 2^-128; extras added to the constant term"""
    d = dict(S=S, rho=[5, 128], bmax=str(bmax), JC=0, MC=1, degree=1)
    if amin: d["amin"] = str(amin)
    for name, width in (("Y", 2), ("c", 3), ("E", 3), ("Z", 2)):
        re = [[[0] * width] for _ in range(2)]; im = [[[0] * width] for _ in range(2)]
        if name == "Y":
            for k, v in enumerate((y0 + extra_y, y1)):
                im[k][0][1] = v; im[k][0][0] = -v                # harmonics -1, +1:  Y(0,-1) = conj Y(0,1) = -i v, Y(0,1) = i v
        d[name] = [re, im]
    d["w"] = [w0 + extra_w, w1]
    raw = json.dumps(d)
    with gzip.open(path, "wt") as f: f.write(raw)
    return hashlib.sha256(raw.encode()).hexdigest()


def build(root, case):
    """folder with centres cA, cB and records dA, dB for a case; returns the --parts string"""
    one = 1 << S
    c0, c1 = 3 * one // 10, one // 10
    y0, y1 = one // 2, one // 20
    w0, w1 = 37 * one // 10, one // 100
    # family f(e) = f0 + f1 s_A on [0, 3/100]; on [3/100, 3/50] the same function is f0 + 2 f1 + f1 s_B
    shift = lambda a, b: a + 2 * b
    extra_w = extra_y = 0
    if case in ("om_fail", "om_pass", "y_fail", "y_pass"):
        delta = RMAX - (0.5 if case.endswith("fail") else 1.5) * RMIN
        if case.startswith("om"): extra_w = int(delta * one)
        else: extra_y = int(delta / 2 * one)               # two harmonics, +-1, move by delta / 2 each
    shA = centre_file(os.path.join(root, "cA.json.gz"), 0, Fraction(3, 100), c0, c1, y0, y1, w0, w1)
    shB = centre_file(os.path.join(root, "cB.json.gz"), Fraction(3, 100), Fraction(3, 50), shift(c0, c1), c1,
                      shift(y0, y1), y1, shift(w0, w1), w1, extra_w, extra_y)
    parts = []
    for tag, amin, bmax, sha in (("A", Fraction(0), Fraction(3, 100), shA), ("B", Fraction(3, 100), Fraction(3, 50), shB)):
        folder = os.path.join(root, "d" + tag); os.makedirs(folder, exist_ok=True)
        width = (bmax - amin) / 3
        for k in range(3):
            rec = dict(a=str(amin + k * width), b=str(amin + (k + 1) * width), closes=True, centre_sha256=sha, code_sha256="x",
                       Z=0.5, Y0=1e-14, Z2=1e9, rmin=RMIN if tag == "A" else RMIN / 4, rmax=RMAX, KDEG=7, mutate=None, J=60,
                       Delta_a="[1 +/- 1]", Delta_b="[1 +/- 1]")
            if case == "radius" and tag == "A" and k == 1: rec["Z2"] *= 1e3
            if case == "open" and tag == "B" and k == 1: rec["closes"] = False
            if case == "sha" and tag == "B" and k == 2: rec["centre_sha256"] = shA
            if case == "endpoint" and tag == "A" and k == 1: rec["a"] = str(Fraction(rec["a"]) + Fraction(1, 10 ** 12))
            if case == "gap" and tag == "A" and k == 1: continue
            if case == "first" and tag == "A" and k == 0: continue
            if case == "last" and tag == "B" and k == 2: continue
            json.dump(rec, open(os.path.join(folder, f"interval_{k}_of_3.json"), "w"))
        parts.append(f"{os.path.join(root, 'c' + tag + '.json.gz')}:{folder}:3")
    return ",".join(parts)


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


def run_theirs(m, parts, out):
    cfg = argparse.Namespace(parts=parts, out=out, mutate=None, centre=None, cut=4)
    with contextlib.redirect_stdout(io.StringIO()):
        return m.cover(cfg)


def run_mine(m, parts):
    cfg = argparse.Namespace(parts=parts, mutate=None)
    with contextlib.redirect_stdout(io.StringIO()):
        return m.check_cover(cfg)


def plant(src_path, table, fault, tmp, name):
    text = open(src_path).read()
    if fault != "none":
        edits = table[fault]
        if isinstance(edits, tuple): edits = [edits]
        for old, new in edits:
            assert text.count(old) == 1, f"{fault}: the text to replace is found {text.count(old)} times"
            text = text.replace(old, new)
    p = os.path.join(tmp, name + ".py")
    open(p, "w").write(text)
    return p


def suite(which, fault):
    tmp = tempfile.mkdtemp(prefix="nkfault_")
    try:
        if which == "theirs":
            p = plant(os.path.join(HERE, "nk_box_second.py"), THEIRS, fault, tmp, "nk_copy_theirs")
            m = load_module(p, "nk_copy_theirs")
            run = lambda parts, out: run_theirs(m, parts, out)
        else:
            p = plant(os.path.join(HERE, "nk_box_low_check.py"), MINE, fault, tmp, "nk_copy_mine")
            m = load_module(p, "nk_copy_mine")
            run = lambda parts, out: run_mine(m, parts)
        bad = []
        for case in CASES:
            root = os.path.join(tmp, case); os.makedirs(root)
            parts = build(root, case)
            rc = run(parts, os.path.join(root, "out"))
            flag = "" if rc == EXPECT[case] else "   <-- differs"
            print(f"  {which:6s} fault {fault:13s} case {case:9s} exit {rc} expected {EXPECT[case]}{flag}")
            if rc != EXPECT[case]: bad.append(case)
        return bad
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def lebesgue(fault):
    """the program's bound of the Lebesgue function against the maximum of the same sum on a grid 100 times finer, at the
    program's node counts 8 (pd 7) and 10 (pd 9); the bound must be at least the maximum and within 3 percent of it"""
    tmp = tempfile.mkdtemp(prefix="nkfault_")
    text = open(os.path.join(HERE, "nk_box_second.py")).read()
    faults = {"markov49": ("(n - 1) ** 2 * 1e-4 / 2", "49 * 1e-4 / 2"), "coarse": ("np.linspace(-1, 1, 20001)", "np.linspace(-1, 1, 2001)"),
              "nomarkov": ("/ (1 - (n - 1) ** 2 * 1e-4 / 2)", ""), "mean": ("return float(tot.max())", "return float(tot.mean())"),
              "scale": ("/ (1 - (n - 1) ** 2 * 1e-4 / 2)", "* 0.9"), "none": None}
    if faults[fault]:
        old, new = faults[fault]; assert text.count(old) == 1; text = text.replace(old, new)
    p = os.path.join(tmp, "nk_copy_leb.py"); open(p, "w").write(text)
    m = load_module(p, "nk_copy_leb")
    ok = True
    for pd in (7, 9):
        t, _ = m.cheb(pd + 1)
        g = np.linspace(-1, 1, 2000001); tot = np.zeros_like(g)
        for i in range(len(t)):
            l = np.ones_like(g)
            for k in range(len(t)):
                if k != i: l *= (g - t[k]) / (t[i] - t[k])
            tot += np.abs(l)
        fine = float(tot.max()); prog = m.lebesgue(t)
        good = fine <= prog <= 1.03 * fine
        print(f"  lebesgue pd {pd}: fine maximum {fine:.6f}, program {prog:.6f}, ratio {prog / fine:.5f}  {'ok' if good else 'DIFFERS'}")
        ok &= good
    shutil.rmtree(tmp, ignore_errors=True)
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("fault", help="none, a fault of THEIRS or MINE (prefix mine:), or lebesgue")
    ap.add_argument("sub", nargs="?", default="none")
    cfg = ap.parse_args()
    if cfg.fault == "lebesgue": return lebesgue(cfg.sub)
    which, fault = ("mine", cfg.fault[5:]) if cfg.fault.startswith("mine:") else ("theirs", cfg.fault)
    if fault != "none" and fault not in (MINE if which == "mine" else THEIRS): raise SystemExit("unknown fault")
    bad = suite(which, fault)
    if cfg.fault == "none" or fault == "none":
        also = suite("mine", "none"); bad += also
    print(("the copy differs from the expected answers on: " + ", ".join(bad)) if bad else "the copy gives every expected answer")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
