#!/usr/bin/env python3
"""far_box_job.py: one node of the box as a self-contained job, and the merge of the nodes' files (#89, proof/A_far_box.md 5.10)

    far_box_job.py run --spec=SPEC.json --out=NODE.json [--tmp=DIR]
    far_box_job.py merge --plan=PLAN.json --nodes=A.json,B.json,... --out=MERGED.json [--allow_versions=1] [--mutate=...] [--record=REC.json --close=CLOSE.json --poly=POLY.json]
    far_box_job.py check [--mutate=...]     the merge on planted node files: a missing, a doubled and a mismatched node are refused; exit 1 when a check fails

SPEC.json: id, e ("n/d", exactly), center (the node's centre .npz, made by c90_73r's method), rho ("1/25"), J, M, M2, Lm, N1, J0 (and optionally lean 0|1, N 200, L 160, threads,
fields and fields_x to use two stored enclosures instead of making them). run makes the node's two enclosures (e = 1/98: far_weighted_cert.py fields; another e: far_box_pilot.py
enclose, whose e must be a float64), runs far_box_node.py run at that e (far_box_efix.py) and writes one JSON: the node's constants and times, the spec, the command, the sha256
of the centre and of every source file loaded, and python-flint, FLINT, numpy, scipy and python versions, machine and host. A node file made on one machine is checked on another by
running the same spec there and comparing the constants (the merge reports the versions it saw and refuses a mix unless told).
PLAN.json: nodes (the ids), e (id -> "n/d"), centers (id -> sha256 of the centre file), fixed (rho, J, M, M2, Lm, N1, J0: the same for every node). merge refuses a missing, a doubled
or a mismatched node and writes the nodes' table and the largest of each constant. With --record it also writes the box record of far_box_record.py (plan.box: [A, B] the e-box;
CLOSE.json: a record of far_box_close.py box; POLY.json: the box's center file, whose sha256 goes in), and refuses a closing that used a constant below a node's."""
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
SELF_HASH = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()
FIXED = ("rho", "J", "M", "M2", "Lm", "N1", "J0")
QUANTITIES = ("a", "a_dag", "bN", "c", "dN")


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def normalize(src, dst, spec):
    """a pilot enclosure's pickle with a real omega and the block's J and M, as far_weighted_block.Fields reads it"""
    import pickle
    sys.path.insert(0, HERE)
    res = pickle.load(open(src, "rb")); om = res["omega"]
    assert abs(complex(om).imag) < 1e-12 and complex(res["e"]).imag == 0, (om, res["e"])
    res["omega"] = float(complex(om).real); res["e"] = float(complex(res["e"]).real); res["J"], res["M"] = int(spec["J"]), int(spec["M"])
    pickle.dump(res, open(dst, "wb"))


def enclosures(spec, e, tmp, py, threads):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads)); N, L = str(spec.get("N", 200)), str(spec.get("L", 160)); ps = []; outs = []
    for tag, X, SG in (("f", 1.02, 0.2), ("fx", 1.2, 0.02)):
        raw = os.path.join(tmp, tag + "_raw.pkl"); outs.append(os.path.join(tmp, tag + ".pkl"))
        cmd = [py, "-u", os.path.join(HERE, "far_box_pilot.py"), "enclose", f"--center={spec['center']}", f"--ere={float(e)!r}", f"--N={N}", f"--L={L}", f"--X={X}", f"--SG={SG}", f"--out={raw}"]
        ps.append(subprocess.Popen(cmd, stdout=open(os.path.join(tmp, tag + ".log"), "w"), stderr=subprocess.STDOUT, env=env, cwd=HERE))
    rc = [p.wait() for p in ps]
    if any(rc): raise SystemExit(f"enclosure failed, exit codes {rc}")
    for tag in ("f", "fx"): normalize(os.path.join(tmp, tag + "_raw.pkl"), os.path.join(tmp, tag + ".pkl"), spec)
    return outs


def run():
    spec = json.load(open(KW["spec"])); e = Fraction(spec["e"]); tmp = KW.get("tmp") or os.path.dirname(os.path.abspath(KW["out"])); os.makedirs(tmp, exist_ok=True)
    assert spec["rho"] == "1/25", "the block's code is written for rho = 1/25"
    if "e" in spec and e != Fraction(1, 98): assert Fraction(float(e)) == e, "an e other than 1/98 is a float64 (the pilot's input)"
    threads = int(spec.get("threads", os.environ.get("OPENBLAS_NUM_THREADS", "8"))); py = sys.executable; t0 = time.time()
    cmd = [py, "-u", os.path.join(HERE, "far_box_node.py"), "run", f"--center={spec['center']}", f"--e={spec['e']}"] + [f"--{k}={spec[k]}" for k in ("J", "M", "M2", "Lm", "N1", "J0")]
    cmd += [f"--lean={spec.get('lean', 0)}", f"--out={KW['out']}.node"]
    if "fields" in spec: cmd += [f"--fields={spec['fields']}", f"--fields_x={spec['fields_x']}"]
    elif e == Fraction(1, 98): cmd += ["--enclose=1", f"--tmp={tmp}"]
    else:
        f, fx = enclosures(spec, e, tmp, py, threads); cmd += [f"--fields={f}", f"--fields_x={fx}"]
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads))
    rc = subprocess.run(cmd, env=env, cwd=HERE).returncode
    if rc: raise SystemExit(f"node failed, exit code {rc}")
    node = json.load(open(KW["out"] + ".node")); node["job"] = dict(spec=spec, spec_sha256=hashlib.sha256(json.dumps(spec, sort_keys=True).encode()).hexdigest(), job_code=SELF_HASH,
                                                                   command=" ".join(cmd), seconds=time.time() - t0, center_sha256=sha(spec["center"]), host=platform.node())
    json.dump(node, open(KW["out"], "w"), indent=1, default=float); os.remove(KW["out"] + ".node")
    print("wrote", KW["out"]); return 0


def refuse(msg):
    print("REFUSED:", msg); return 1


def merge_nodes(plan, nodes, allow_versions=False, mutate=None):
    """(table, largest, error): the error is a string when the nodes do not match the plan"""
    want = list(plan["nodes"]); ids = [n["job"]["spec"]["id"] for n in nodes]
    dup = sorted({i for i in ids if ids.count(i) > 1})
    if dup and mutate != "nodup": return None, None, f"node(s) {dup} given twice"
    missing = [i for i in want if i not in ids]
    if missing and mutate != "nomissing": return None, None, f"node(s) {missing} missing"
    extra = [i for i in ids if i not in want]
    if extra: return None, None, f"node(s) {extra} are not in the plan"
    ref = nodes[0]
    for n in nodes:
        i = n["job"]["spec"]["id"]; sp = n["job"]["spec"]
        if mutate != "noe" and Fraction(sp["e"]) != Fraction(plan["e"][i]): return None, None, f"node {i}: e {sp['e']} is not the plan's {plan['e'][i]}"
        if mutate != "nocentre" and n["job"]["center_sha256"] != plan["centers"][i]: return None, None, f"node {i}: its centre file is not the plan's (sha256 {n['job']['center_sha256'][:12]})"
        if n["meta"]["center"] != n["job"]["center_sha256"]: return None, None, f"node {i}: the node ran on another centre file than the job names"
        if mutate != "nofixed":
            for k in FIXED:
                if str(sp[k]) != str(plan["fixed"][k]): return None, None, f"node {i}: {k} {sp[k]} is not the plan's {plan['fixed'][k]}"
        if n["meta"]["sources"] != ref["meta"]["sources"] and mutate != "nocode": return None, None, f"node {i}: its source files differ from node {ref['job']['spec']['id']}'s"
        if n["meta"]["versions"] != ref["meta"]["versions"] and not allow_versions:
            return None, None, f"node {i}: versions {n['meta']['versions']} differ from node {ref['job']['spec']['id']}'s {ref['meta']['versions']}"
        if any(not (v == v and v < float("inf")) for v in n["cert"].values()): return None, None, f"node {i}: a certified constant is not finite: {n['cert']}"
    table = {n["job"]["spec"]["id"]: {q: n["cert"][q] for q in QUANTITIES if q in n["cert"]} for n in nodes}
    largest = {q: max(t[q] for t in table.values()) for q in QUANTITIES}
    return table, largest, None


def merge():
    plan = json.load(open(KW["plan"])); nodes = [json.load(open(p)) for p in KW["nodes"].split(",")]
    table, largest, err = merge_nodes(plan, nodes, KW.get("allow_versions") == "1", MUTATE)
    if err: return refuse(err)
    print(f"{'node':8s}" + "".join(f"{q:>14s}" for q in QUANTITIES))
    for i, t in table.items(): print(f"{i:8s}" + "".join(f"{t[q]:14.8g}" for q in QUANTITIES))
    print(f"{'largest':8s}" + "".join(f"{largest[q]:14.8g}" for q in QUANTITIES))
    merged = dict(plan=plan, table=table, largest=largest, versions=nodes[0]["meta"]["versions"], sources=nodes[0]["meta"]["sources"])
    if "out" in KW: json.dump(merged, open(KW["out"], "w"), indent=1)
    if "record" in KW:
        import far_box_record as rec
        try: r = rec.make(plan, merged, json.load(open(KW["close"])), KW["poly"])
        except (rec.Refused, KeyError) as err: return refuse(f"record: {err!r}")
        json.dump(r, open(KW["record"], "w"), indent=1); print("record:", rec.show(r))
    return 0


def fake(i, e, centre, base):
    import copy
    n = copy.deepcopy(base); n["job"]["spec"]["id"] = i; n["job"]["spec"]["e"] = e; n["job"]["center_sha256"] = centre; n["meta"]["center"] = centre; return n


def check():
    base = json.load(open(KW["base"])) if "base" in KW else None
    if base is None:
        base = dict(cert=dict(a=0.05, a_dag=9e7, bN=0.59, c=0.07, dN=0.39), meta=dict(center="c0", sources={"m": "h"}, versions=dict(python_flint="0.9.0", flint="3.6.0")),
                    job=dict(spec=dict(id="x", e="1/98", rho="1/25", J=90, M=37, M2=65, Lm=216, N1=140, J0=90), center_sha256="c0"))
    fixed = {k: base["job"]["spec"][k] for k in FIXED}; es = {"n0": "1/98", "n1": "1/120", "n2": "1/173"}; cs = {i: f"c{k}" for k, i in enumerate(es)}
    plan = dict(nodes=list(es), e=es, centers=cs, fixed=fixed); good = [fake(i, es[i], cs[i], base) for i in es]; bad = 0
    def ok(c, msg):
        nonlocal bad; print(("  ok   " if c else "  FAIL ") + msg); bad += not c
    t, lg, err = merge_nodes(plan, good, False, MUTATE); ok(err is None and lg["a_dag"] == 9e7, f"the three planted nodes merge: {err}")
    for name, nodes, kw in (("a missing node", good[:2], {}), ("a doubled node", good + [good[1]], {}), ("a node not in the plan", good + [fake("n9", "1/130", "c9", base)], {})):
        _, _, err = merge_nodes(plan, nodes, False, MUTATE); ok(err is not None, f"{name} is refused: {err}")
    w = [fake(i, es[i], cs[i], base) for i in es]; w[1]["job"]["spec"]["e"] = "1/121"; _, _, err = merge_nodes(plan, w, False, MUTATE); ok(err is not None, f"a node at another e is refused: {err}")
    w = [fake(i, es[i], cs[i], base) for i in es]; w[2]["job"]["spec"]["M"] = 33; _, _, err = merge_nodes(plan, w, False, MUTATE); ok(err is not None, f"a node with another M is refused: {err}")
    w = [fake(i, es[i], cs[i], base) for i in es]; w[0]["job"]["center_sha256"] = "zz"; w[0]["meta"]["center"] = "zz"; _, _, err = merge_nodes(plan, w, False, MUTATE); ok(err is not None, f"a node on another centre file is refused: {err}")
    w = [fake(i, es[i], cs[i], base) for i in es]; w[1]["meta"]["sources"] = {"m": "other"}; _, _, err = merge_nodes(plan, w, False, MUTATE); ok(err is not None, f"a node from other code is refused: {err}")
    w = [fake(i, es[i], cs[i], base) for i in es]; w[2]["meta"]["versions"] = dict(python_flint="0.9.0", flint="3.5.0"); _, _, err = merge_nodes(plan, w, False, MUTATE)
    ok(err is not None, f"a node with another FLINT is refused: {err}"); _, _, err = merge_nodes(plan, w, True, MUTATE); ok(err is None, "the same with --allow_versions=1 merges")
    w = [fake(i, es[i], cs[i], base) for i in es]; w[0]["cert"]["dN"] = float("inf"); _, _, err = merge_nodes(plan, w, False, MUTATE); ok(err is not None, f"an infinite constant is refused: {err}")
    import tempfile
    import far_box_record as rec
    pf = os.path.join(tempfile.mkdtemp(), "poly.json"); open(pf, "w").write("{}"); t, lg, err = merge_nodes(plan, good, False, MUTATE); merged = dict(largest=lg)
    close = dict(a=lg["a"] * 1.01, adag=lg["a_dag"] * 1.01, bN=lg["bN"] * 1.01, c=lg["c"] * 1.01, dN=lg["dN"] * 1.01, d2=0.1, dH=0.5, bQ=0.1, kz2=7000.0, closes=True, test=dict(lam=0.8, Z=0.9, C=1e9, R=1e-17, radius=2.1e-16, margin=2.0, ok=True))
    try: r = rec.make(dict(plan, box=["1/173", "1/98"]), merged, close, pf); ok(r["poly_sha256"] == sha(pf) and r["J"] == 90 and r["M"] == 37, "the merge's record holds the plan's block and the center's hash")
    except rec.Refused as e: ok(False, f"the record is refused: {e}")
    try: rec.make(dict(plan, box=["1/173", "1/98"]), merged, dict(close, dN=lg["dN"] * 0.9), pf); ok(False, "a closing with a dN below the nodes' is accepted")
    except rec.Refused as e: ok(True, f"a closing with a dN below the nodes' is refused: {str(e)[:80]}")
    print("check passed" if not bad else f"check FAILED ({bad})"); return 1 if bad else 0


if __name__ == "__main__":
    sys.exit({"run": run, "merge": merge, "check": check}[POS[0] if POS else "check"]())
