#!/usr/bin/env python3
"""One strip of a line by mode_box.py and by faulty copies of it, for the review of proof/A_all_modes_box.md.

    python3 mode_box_review_mutants.py FIELDS.npz RECORDS.jsonl --row=10 --out=DIR [--only=base,alias0]
        [--fields0=FIELDS0.npz] [--procs=3]

--row: the record's line number (from 1); its strip is run again. --fields0: the fields built with --radius=0 (the
copy "radius0"). Each copy is mode_box.py with the replacements of COPIES, written to DIR. The check: the unchanged
program gives the record's numbers, and every faulty copy either refuses the strip or gives other numbers. Exit 0 when
it holds. --mutate=null adds a copy with no change, which must fail the check.

    python3 mode_box_review_mutants.py one DIR mode_box_base FIELDS.npz RE FROM R --M2=71 --dm=26 --want=refused

One strip with the copy in DIR. Exit 1 when the strip is not what --want says (passes or refused). "repair" is not a faulty copy: it bounds
S3 and Se without dividing them by ap, and only its numbers are printed.
"""
import importlib
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--") and "=" in v)
J, M = 60, 31
KEYS = ("nu", "es", "eps", "near", "high", "wide", "XA", "regular", "border", "cuts", "errors")

# name: (replacements in mode_box.py, its --mutate, faulty)
COPIES = {
    "base": ([], None, False),
    "rows": ([("g.ap * Y) + up(g.r * p); bp_", "g.ap * Y) - up(g.r * p); bp_")], None, True),
    "alias0": ([("return float(p[N:].sum())", "return 0.0")], None, True),
    "chi": ([("chi[s.M + 2] = 0.0;", "chi = {m: chi[s.M] for m in chi}; chi[s.M + 2] = 0.0;")], None, True),
    "radius0": ([], None, True),
    "halfe": ([('s.box = str(o["box"])\n', 's.box = str(o["box"]); s.h = s.h / 2; s.e = s.ec + (s.e - s.ec) / 2\n')],
              None, True),
    "energy": ([], "energy", True),
    "inverse": ([], "inverse", True),
    "half": ([], "half", True),
    "repair": ([("size(S3, g.ap) + u * size(m3, g.ap)", "size(S3, 1.0) + u * size(m3, 1.0)"),
                ("most(Se / g.ap)", "most(Se)"), ('+ a(hi["eR"])) / g.ap)', '+ a(hi["eR"])))')], None, False),
}


def one(folder, name, fields, re_, frm, r):
    """the strip with the copy in folder; prints its info as one line of JSON"""
    sys.path[:0] = [folder, HERE]
    mb = importlib.import_module(name)
    for v in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[v] = "1"
    s = mb.Piece(fields, J, M)
    h = float(np.float32(float(r)))
    lam = complex(float(re_), float(frm) + h * (1 - 1e-6))
    with ProcessPoolExecutor(int(kw.get("procs", 3)), mp_context=get_context("spawn"), initializer=mb._start,
                             initargs=(fields, J, M)) as pool:
        ok, info = s.piece(lam, h, 0.97, pool)
    print("INFO " + json.dumps(dict(info, ok=ok is not None)), flush=True)
    return int("want" in kw and (ok is not None) != (kw["want"] == "passes"))


def apart(a, b):
    """the largest relative difference of the numbers two runs share"""
    d = [abs(a[k] - b[k]) / max(abs(a[k]), abs(b[k]), 1e-300) for k in KEYS if k in a and k in b]
    return max(d) if d else float("inf")


def main(fields, records):
    rec = [json.loads(v) for v in open(records)]
    rec = rec[int(kw["row"]) - 1]
    out = kw["out"]
    os.makedirs(out, exist_ok=True)
    source = open(os.path.join(HERE, "mode_box.py")).read()
    copies = dict(COPIES)
    if kw.get("mutate") == "null":
        copies = {"base": COPIES["base"], "null": ([], None, True)}
    names = kw["only"].split(",") if "only" in kw else list(copies)
    if "radius0" in names and "fields0" not in kw:
        names.remove("radius0")
        print("radius0 left out: no --fields0")
    got, bad = {}, []
    for name in ["base"] + [n for n in names if n != "base"]:
        changes, mutate, faulty = copies[name]
        text = source
        for old, new in changes:
            assert text.count(old) == 1, (name, old)
            text = text.replace(old, new)
        module = f"mode_box_{name}"
        with open(os.path.join(out, module + ".py"), "w") as f:
            f.write(text)
        args = [sys.executable, os.path.abspath(__file__), "one", out, module,
                kw["fields0"] if name == "radius0" else fields, str(rec["re"]), repr(rec["frm"]), repr(rec["r"]),
                f"--M2={rec['M2']}", f"--dm={rec['Lm'] - rec['M2']}", f"--procs={kw.get('procs', 3)}"]
        if mutate:
            args.append(f"--mutate={mutate}")
        t = time.time()
        with open(os.path.join(out, name + ".log"), "w") as log:
            rc = subprocess.run(args, stdout=log, stderr=log).returncode
        lines = [v for v in open(os.path.join(out, name + ".log")) if v.startswith("INFO ")]
        if not lines:
            print(f"{name:8s} stopped without a result, rc {rc} ({time.time() - t:.0f} s)", flush=True)
            got[name] = None
            bad += [name] if name == "base" else []
            continue
        got[name] = info = json.loads(lines[-1][5:])
        text = "  ".join(f"{k} {info[k]:.6g}" for k in KEYS if k in info)
        if name == "base":
            d = apart(info, rec)
            bad += [] if info["ok"] and d < 1e-9 else [name]
            print(f"{name:8s} {'passes' if info['ok'] else 'REFUSED'}, {d:.1e} from the record  {text}", flush=True)
        else:
            d = apart(info, got["base"]) if got["base"] else float("inf")
            same = info["ok"] and d < 1e-12
            bad += [name] if faulty and same else []
            what = "passes" if info["ok"] else "refuses"
            print(f"{name:8s} {what}, {d:.1e} from base  {text}", flush=True)
        with open(os.path.join(out, "mutants.json"), "w") as f:
            json.dump(dict(row=int(kw["row"]), record=rec, got=got), f, indent=1)
    print("PASS" if not bad else "FAIL " + " ".join(bad))
    return 1 if bad else 0


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[0] == "one":
        sys.exit(one(*a[1:]))
    else:
        sys.exit(main(*a))
