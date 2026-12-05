#!/usr/bin/env python3
"""The registry of stages for the coverage column of the float64 audit table (#1185): what each stage of a producer sees when it runs in full.

    python3 float64_audit_stages.py REGISTRY.json SCRIPT PREFIX STAGE... [--note=TEXT]
        for each STAGE reads PREFIX+STAGE+".json" (float64_audit.py --json of the stage's run with the stored work of that stage removed in a scratch
        copy) and PREFIX+STAGE+".out" (its last line, `exit RC seconds S`, if there; a run that crashed, with a traceback or an exit above 1, is refused: exit 1 alone is a failed check of the stage), and writes REGISTRY.json[SCRIPT] = {note, stages: {STAGE: {calls, fits,
        seconds}}}. calls: the audited calls and the calls of tolerance rows (float64_audit.run_calls); fits: the fit sites (np.polyfit, lstsq, solve,
        lu_solve of numpy and scipy) among the calls, as `func at file:line`. Other scripts' entries in REGISTRY.json are kept.
    python3 float64_audit_stages.py --selftest
        a planted run directory: the stages' calls and fits are read back as planted, and a stage with a run that crashed or has no json is refused.

float64_audit_table.py reads REGISTRY.json (data/float64_audit_stages.json) and names, in the column stages_no_calls and with coverage `partial`, each stage of
the script that has calls here and whose run in the table's run directory saw none: a run that took its work from a stored file sees none of the stage's calls.
A stage with no calls here (a table that prints a stored file) is not named. A stage whose full run would take more than the cap of a run is not in the
registry (its note says so), and so is never named: its absence from the registry is not a claim that it has no calls.
"""
import importlib.util
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("float64_audit", os.path.join(HERE, "float64_audit.py"))
fa = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fa)
FITS = {"np.polyfit", "np.linalg.lstsq", "np.linalg.solve", "scipy.linalg.lstsq", "scipy.linalg.solve", "scipy.linalg.lu_solve", "np.polynomial.polynomial.polyfit"}


def read_stage(prefix, stage):
    """{calls, fits, seconds} of one stage's run: json and out files of the run, refused when the run did not end with exit 0"""
    out = open(prefix + stage + ".out", encoding="utf-8", errors="replace").read() if os.path.exists(prefix + stage + ".out") else ""
    m = re.findall(r"^exit (\d+) seconds (\d+)", out, re.M)
    if m and (int(m[-1][0]) > 1 or m[-1][0] == "1" and "Traceback" in out):         # exit 1 without a traceback: a check of the stage itself failed, the run is whole
        raise SystemExit(f"{prefix}{stage}: the run stopped (exit {m[-1][0]})")
    j = json.load(open(prefix + stage + ".json", encoding="utf-8"))
    sites = j["sites"]
    fits = sorted({f"{s['func']} at {s['where']}" for s in sites if s["func"] in FITS and s["tol"] is None and s["audited"] > 0})
    return dict(calls=fa.run_calls(sites), fits=fits, seconds=int(m[-1][1]) if m else None)


def add(registry, script, prefix, stages, note=""):
    reg = json.load(open(registry, encoding="utf-8")) if os.path.exists(registry) else {}
    reg[script] = dict(note=note, stages={st: read_stage(prefix, st) for st in stages})
    with open(registry, "w", encoding="utf-8", newline="\n") as f:
        json.dump(reg, f, indent=1, sort_keys=True)
        f.write("\n")
    return reg[script]


def selftest():
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        site = lambda func, where, a, tol=None: dict(func=func, where=where, calls=a + 2, audited=a, tol=tol)
        runs = {"fit": [site("np.polyfit", "x.py:1", 4), site("np.exp", "x.py:2", 3)], "tol": [site("scipy.optimize.minimize", "x.py:3", 0, dict(tol_rel=1e-8))],
                "table": []}
        for st, sites in runs.items():
            json.dump(dict(sites=sites, skipped=[]), open(os.path.join(d, f"p_{st}.json"), "w"))
            open(os.path.join(d, f"p_{st}.out"), "w").write(f"start\nexit 0 seconds {len(st)}\n")
        e = add(os.path.join(d, "reg.json"), "a.py", os.path.join(d, "p_"), list(runs), "planted")
        want = {"fit": (7, ["np.polyfit at x.py:1"], 3), "tol": (2, [], 3), "table": (0, [], 5)}
        ok = all((e["stages"][st]["calls"], e["stages"][st]["fits"], e["stages"][st]["seconds"]) == w for st, w in want.items())
        print(f"  calls, fits, seconds read back: {'ok' if ok else 'WRONG ' + repr(e['stages'])}")
        json.dump(dict(sites=[], skipped=[]), open(os.path.join(d, "p_bad.json"), "w"))
        for name, text, refuse in (("bad", "exit 2 seconds 2\n", True), ("trace", "Traceback (most recent call last):\nexit 1 seconds 2\n", True), ("failed", "FAIL a check\nexit 1 seconds 2\n", False)):
            open(os.path.join(d, f"p_{name}.out"), "w").write(text)
            json.dump(dict(sites=[], skipped=[]), open(os.path.join(d, f"p_{name}.json"), "w"))
            try:
                read_stage(os.path.join(d, "p_"), name)
                refused = False
            except SystemExit:
                refused = True
            print(f"  run `{text.strip().splitlines()[0]} ... exit`: {'refused' if refused else 'accepted'}: {'ok' if refused == refuse else 'WRONG'}")
            ok &= refused == refuse
    print("selftest:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["--selftest"]:
        sys.exit(selftest())
    note = next((x.split("=", 1)[1] for x in a if x.startswith("--note=")), "")
    a = [x for x in a if not x.startswith("--note=")]
    if len(a) < 4:
        print(__doc__)
        sys.exit(2)
    r = add(a[0], a[1], a[2], a[3:], note)
    for st, v in r["stages"].items():
        print(f"{st:12s} calls {v['calls']:5d}  seconds {v['seconds']}  fits {v['fits']}")
