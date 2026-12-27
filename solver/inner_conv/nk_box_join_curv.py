#!/usr/bin/env python3
"""nk_box.py join with the second derivative's bound of commit 1dde7ce1c (#361, proof/A_all_second_box.md).

    python3 nk_box_join_curv.py join LO HI K DIR J M N [the options the samples were made with] [--source=FILE] [--mutate=curv|center|inverse0]

The samples' tag hashes nk_point.py, so a join run from 1dde7ce1c refuses samples made before it. This script imports nk_box.py and nk_point.py as they are on disk, which
keeps the tag, and replaces in memory only Point.curvature, adding the function slope it calls, from the nk_point.py of 1dde7ce1c: from git, or from --source=FILE. It runs
join twice, with Cauchy's estimate of the files on disk and with the new bound, and prints both. The samples do not use the bound.
It stops unless that file and the five on disk have the sha256 written below, so run it in a checkout with the samples' nk_point.py.

It refuses samples whose H is frozen above different powers (nk_box_tau.py): a bound on the ellipses at one power does not go with a tau at another.

Its own check: with S(t) = |X'A| k(t) G(t) of grow, which majorizes the derivative's parts, S has no negative coefficient, so the second difference of S at 0, h, 2h is at
least S''(0) and, for h small, at most any 2 (S(t) - S(0) - t S'(0))/(t - r)^2: the new C must be at least it at every call. --mutate=curv halves the new C and must be
refused. That S majorizes K is checked by nk_curvature_check.py of 1dde7ce1c, not here. --mutate=center and --mutate=inverse0 are the box's controls, passed on to join.
Exit 0 only if the check passes and the join with the new bound closes. --source and --mutate=curv are taken off the command line before nk_box.py reads it: every other
option is part of the tag."""
import ast
import hashlib
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMMIT = "1dde7ce1c"
SOURCE = "a17507fca38755d620e76ffad189a7077d0854e6b95e96a7cf5263cdac2da29f"  # its nk_point.py
SAMPLES = {  # the files the samples were made with; the tag leaves out the last two
    "nk_box.py": "a9d27153bcfc642bbb048345546ec508b6ce51d13c3f8be457bdcf293f1d572f",
    "nk_point.py": "84a1e3ccc6b64990a97870756b36a2872ed05068583f74fca6cd4e8185ca39ce",
    "nk_fixed.py": "d3f3b95bd18eb55420d8115b23dd1fe92fddc55132c23849547ddd4d70e378f4",
    "nk_cert.py": "cca0c4c491c7ad59d1670ffa8040fbc06aa5a4e97a3b97e39545011d08c37b43",
    "conv.py": "b3c0af38302dae09a13295a6e96734829b44596747ffd84ea74ec389265f9bdf",
}
source = next((v.split("=", 1)[1] for v in sys.argv[1:] if v.startswith("--source=")), None)
halve = "--mutate=curv" in sys.argv
sys.argv = [sys.argv[0]] + [v for v in sys.argv[1:] if not v.startswith("--source=") and v != "--mutate=curv"]

if source:
    with open(source, "rb") as f:
        text = f.read()
else:
    text = subprocess.run(["git", "show", f"{COMMIT}:solver/inner_conv/nk_point.py"], cwd=HERE, check=True, capture_output=True).stdout
text = text.replace(b"\r\n", b"\n")
sums = {v: hashlib.sha256(open(os.path.join(HERE, v), "rb").read().replace(b"\r\n", b"\n")).hexdigest() for v in SAMPLES}
wrong = [v for v in SAMPLES if sums[v] != SAMPLES[v]] + ([] if hashlib.sha256(text).hexdigest() == SOURCE else [source or COMMIT])
if wrong:
    sys.exit(f"REFUSED: not the bytes this join was reviewed with: {', '.join(wrong)}")
print(f"Point.curvature and slope taken from {source or COMMIT + ' by git'}; on disk: " + ", ".join(f"{k} {v[:12]}" for k, v in sums.items()), flush=True)

import numpy as np  # noqa: E402

args = [v for v in sys.argv[1:] if not v.startswith("--")]
assert args[:1] == ["join"], "only join"
ending = next((v.split("=", 1)[1] for v in sys.argv[1:] if v.startswith("--mutate=")), "")
frozen = {int(v["freeze"]) if "freeze" in v.files else 0 for v in (np.load(os.path.join(args[4], f"s{args[7]}_{i}{ending}.npz")) for i in range(int(args[7])))}
if len(frozen) > 1 and not ending:
    sys.exit(f"REFUSED: the samples have H frozen above different powers: {sorted(frozen)} (0: the window's end)")
print(f"H frozen above {'the window' if not max(frozen) else max(frozen)} in the samples", flush=True)

import nk_box  # noqa: E402  both read their options at import
import nk_point  # noqa: E402

tree = ast.parse(text.decode("utf-8"))
point = next(n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == "Point")
found = {}
for node in (next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "slope"), next(n for n in point.body if isinstance(n, ast.FunctionDef) and n.name == "curvature")):
    exec(compile(ast.Module(body=[node], type_ignores=[]), f"{COMMIT}:nk_point.py", "exec"), nk_point.__dict__, found)
    if node.name == "slope":
        nk_point.slope = found["slope"]
old, new = nk_point.Point.curvature, found["curvature"]
worst, checked, most = 0.0, 0, {}


def bound(label, fn, check):
    def curvature(p, r, XA, n, w0, e0):
        global worst, checked
        C, t = fn(p, r, XA, n, w0, e0)
        if check:
            if halve:
                C /= 2
            checked += 1
            if C < float("inf"):  # an infinite C is a bound, and no join closes with it
                h = 1e-3
                S = lambda t: XA / (1 - t / w0) * nk_point.grow(n, p.rf, e0, y1=t, k=1 / (1 - t / w0))["G"]
                worst = max(worst, (S(2 * h) - 2 * S(h) + S(0.0)) / h**2 / C)
        most[label] = max(most.get(label, 0.0), C)
        return C, t

    return curvature


codes = []
for label, fn, check in (("Cauchy's", old, False), (f"{COMMIT}'s", new, True)):
    nk_point.Point.curvature = bound(label, fn, check)
    print(f"== join with the second derivative's bound of {label} estimate", flush=True)
    codes.append(nk_box.main())
ok = checked > 0 and worst <= 1 + 1e-3
print("== " + "; ".join(f"{label} C {most.get(label, float('nan')):.3e}: {'CLOSES' if code == 0 else 'DOES NOT CLOSE'}" for label, code in zip(("Cauchy's", COMMIT + "'s"), codes)))
print(f"{'PASS' if ok else 'REFUSED'}: the second difference of the majorant is {worst:.3f} of the new C at {checked} calls, 1 allowed")
sys.exit(0 if ok and codes[1] == 0 else 1)
