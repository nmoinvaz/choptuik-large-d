#!/usr/bin/env python3
"""far_box_defect.py: the 200-bit defect bound of a node's refined centre at the node's e, and the merge of the 41 bounds (#89, proof/A_far_box.md 5.14)

    far_box_defect.py run --center=C.npz --out=D.json [--fields=f.pkl --fields_x=fx.pkl | --tmp=DIR --threads=8] [--J=90 --M=37 --L=220 --J0=90 --Lm=216 --a=0.02 --N=200 --Lenc=160]
    far_box_defect.py node DIR [--threads=8]                                            DIR holds one centre file *.npz: writes DIR/defect.json (enclosures and logs in DIR/tmp), prints the peak memory
    far_box_defect.py merge --plan=PLAN.json --dir=DIR --out=DEFECTS.json [--prefix=d]   DIR/d<k>.json of every node n<k> of the plan; refuses a missing, a foreign or a tampered file
    far_box_defect.py verify DEFECTS.json [--plan=PLAN.json --dir=DIR]                  re-reads the files the merge names and checks every hash again
    far_box_defect.py check [--mutate=nofix|nohash|nocentre|noe] [--center=C.npz --fields=f.pkl --fields_x=fx.pkl]   planted checks; exit 1 when one fails

`far_weighted_defect.py bound` writes e = 1/98 in two places (rows_in_balls, outside_in_balls) and reads far_weighted_block.py, which writes it in four more. This file installs
far_weighted_block at the centre file's e (far_box_efix.py), executes a copy of far_weighted_defect.py whose three literals of 1/98 are that e, replaces fc.Center by one that reads
the file's float64 e exactly (far_box_refine.CenterE), and calls bound(). Nothing on disk is changed. `block` is |X'PF|_*, `rest` is ||(1 - P)F||_w, both in balls at 200 bits
(*certified* for the enclosures `fields` and `fields_x`, which are made here by far_box_pilot.py enclose at the file's e unless given): they are the box closing's R_NODE and R_REST
at that node. A defect file names its centre by sha256 and carries the sha256 of its own body: an edited number fails the second, another node's file the first. The second is not a
signature: a file written again by hand with a fresh body hash passes it, and only the centre hash and the node's rerun (the file's command) tie it to the centre. Run from solver/inner_conv."""
import hashlib
import json
import os
import platform
import resource
import sys
import time
import types
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
KIND, KIND_ALL = "far_box_defect", "far_box_defects"
SRC = os.path.join(HERE, "far_weighted_defect.py")
LITERAL, COUNT = "arb(1) / 98", 3


class Refused(Exception):
    pass


def sha(path):
    return hashlib.sha256(open(os.path.expanduser(path), "rb").read()).hexdigest()


def body_sha(d):
    return hashlib.sha256(json.dumps({k: v for k, v in d.items() if k != "body_sha256"}, sort_keys=True).encode()).hexdigest()


def stamp(d):
    return dict(d, body_sha256=body_sha(d) if MUTATE != "nohash" else "0" * 64)


def patched_source(e):
    """far_weighted_defect.py with e = n / d for its literals of 1/98; (text, sha256 of the original)"""
    e = Fraction(e); raw = open(SRC, "rb").read(); text = raw.decode()
    assert text.count(LITERAL) == COUNT, f"far_weighted_defect.py: {text.count(LITERAL)} copies of {LITERAL!r}, expected {COUNT}"
    marker = "from flint import acb, arb, ctx, fmpz_poly  # noqa: E402\n"; assert text.count(marker) == 1
    helpers = f"\n_EN, _ED = {e.numerator}, {e.denominator}\n\n\ndef _E():\n    return arb(_EN) / _ED\n"
    return text.replace(LITERAL, "_E()").replace(marker, marker + helpers), hashlib.sha256(raw).hexdigest()


def load_at(e, argv):
    """far_weighted_defect at e as a module, with argv as its command line"""
    import far_box_efix as ef
    ef.install(Fraction(e) if MUTATE != "nofix" else Fraction(1, 98))
    old = sys.argv; sys.argv = ["far_weighted_cert.py"]
    try: import far_weighted_cert as fc
    finally: sys.argv = old
    from flint import arb, ctx

    class CenterE(fc.Center):
        def __init__(s, path, N, L, D=100):
            super().__init__(path, N, L, D); ctx.prec = 200
            q = Fraction(float(np.load(path)["e"]))
            if MUTATE != "nofix": s.e = arb(q.numerator) / q.denominator; s.e1 = s.e / (1 - s.e)
    fc.Center = CenterE
    text, orig = patched_source(e if MUTATE != "nofix" else Fraction(1, 98)); mod = types.ModuleType("far_weighted_defect_at_e"); mod.__file__ = SRC
    sys.argv = ["far_weighted_defect.py", "bound"] + argv
    try: exec(compile(text, SRC, "exec"), mod.__dict__)
    finally: sys.argv = old
    return mod, orig


def center_e(path):
    return Fraction(float(np.load(path)["e"]))


def tied(path, center, out):
    """a copy of an enclosure's pickle that names the centre by its sha256, written only when the array of Y rebuilt from the centre file at its e equals the enclosure's (as far_weighted_cert.py verify checks) and its omega and e are the file's; the pilot's pickles carry no hash"""
    import pickle
    fb = sys.modules["far_weighted_block"]; fc = sys.modules["far_weighted_cert"]; res = fb._Unpickler(open(path, "rb")).load()
    from flint import ctx
    ctx.prec = 200; fc.setup(res["N"], res["L"], res["X"], res["SG"]); ct = fc.Center(center, res["N"], res["L"]); Y = fc.Fx.of_acb(ct.rows); z = np.load(center)
    if not ((Y.re == res["Y"].re).all() and (Y.im == res["Y"].im).all()): raise Refused(f"{os.path.basename(path)}: the array of Y is not the centre file's")
    if float(res["omega"]) != float(ct.omega) or float(res["e"]) != float(z["e"]): raise Refused(f"{os.path.basename(path)}: omega or e are not the centre file's")
    res["center_sha256"] = ct.sha; pickle.dump(res, open(out, "wb")); return out


def bound_of(center, fields, fields_x, o, out):
    """the bound of one centre; the dict far_weighted_defect.bound writes, from the module at the file's e"""
    e = center_e(center); load_at(e, []); d = os.path.dirname(os.path.abspath(out))
    f, fx = (tied(p, center, os.path.join(d, os.path.basename(out) + "." + t + ".pkl")) for p, t in ((fields, "f"), (fields_x, "fx")))
    argv = [f"--center={center}", f"--fields={f}", f"--fields_x={fx}", f"--out={out}"] + [f"--{k}={o[k]}" for k in ("J", "M", "L", "J0", "Lm", "a")]
    mod, orig = load_at(e, argv); rc = mod.bound()
    if rc: raise Refused(f"bound returned {rc}")
    return json.load(open(out)), orig


def peak_gib():
    """peak resident memory of this process and of its largest child, in GiB (enclosures run as child processes)"""
    div = 2.0 ** 30 if sys.platform == "darwin" else 2.0 ** 20
    return max(resource.getrusage(r).ru_maxrss for r in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)) / div


def node():
    """the bound of the one centre file in a folder, enclosures included; the folder is the whole input"""
    d = os.path.abspath(POS[1]); cs = sorted(f for f in os.listdir(d) if f.endswith(".npz"))
    if len(cs) != 1: raise Refused(f"{d} holds {len(cs)} .npz files, expected one centre file")
    KW.update(center=os.path.join(d, cs[0]), out=os.path.join(d, "defect.json"), tmp=os.path.join(d, "tmp")); return run()


def run():
    center = os.path.abspath(KW["center"]); o = {k: KW.get(k, d) for k, d in (("J", 90), ("M", 37), ("L", 220), ("J0", 90), ("Lm", 216), ("a", 0.02))}; t0 = time.time()
    tmp = KW.get("tmp") or os.path.dirname(os.path.abspath(KW["out"])); os.makedirs(tmp, exist_ok=True); e = center_e(center)
    if "fields" in KW: f, fx = KW["fields"], KW["fields_x"]
    else:
        import far_box_job as fj
        spec = dict(center=center, J=int(o["J"]), M=int(o["M"]), N=int(KW.get("N", 200)), L=int(KW.get("Lenc", 160)))
        f, fx = fj.enclosures(spec, float(e), tmp, sys.executable, int(KW.get("threads", 8)))
    raw, orig = bound_of(center, f, fx, o, os.path.join(tmp, os.path.basename(KW["out"]) + ".bound"))
    d = dict(kind=KIND, center=os.path.basename(center), center_sha256=sha(center), e=str(e), J=int(o["J"]), M=int(o["M"]), J0=int(o["J0"]), Lm=int(o["Lm"]), L=int(o["L"]), a=float(o["a"]),
             block=raw["block"], rest=raw["rest"], remainder=raw["remainder"], a_dag=raw["a_dag"], a_section=raw["a_section"], n=raw["n"], fields_sha256=sha(f), fields_x_sha256=sha(fx),
             code=dict(defect=sha(__file__), far_weighted_defect=orig, efix=sha(os.path.join(HERE, "far_box_efix.py"))), seconds=time.time() - t0, peak_gib=round(peak_gib(), 2), host=platform.node(),
             command=" ".join(sys.argv))
    json.dump(stamp(d), open(KW["out"], "w"), indent=1); print(f"wrote {KW['out']}: block {raw['block']:.4e} rest {raw['rest']:.4e} at e {float(e)!r}, peak {d['peak_gib']} GiB"); return 0


def read_one(path, want_center_sha=None, want_e=None, want=None):
    """the verified defect file; Refused names what is wrong"""
    try: d = json.load(open(path))
    except (OSError, ValueError) as err: raise Refused(f"{os.path.basename(path)}: unreadable ({err})")
    if d.get("kind") != KIND: raise Refused(f"{os.path.basename(path)}: kind {d.get('kind')!r}, not {KIND}")
    if d.get("body_sha256") != body_sha(d): raise Refused(f"{os.path.basename(path)}: its body hash does not match (an edited file)")
    for k in ("block", "rest", "center_sha256", "e", "J", "M", "J0"):
        if k not in d: raise Refused(f"{os.path.basename(path)}: no field {k!r}")
    if not (d["block"] == d["block"] and 0 < d["block"] < 1 and d["rest"] == d["rest"] and 0 < d["rest"] < 1): raise Refused(f"{os.path.basename(path)}: block {d['block']!r} rest {d['rest']!r} are not in (0, 1)")
    if want_center_sha is not None and d["center_sha256"] != want_center_sha: raise Refused(f"{os.path.basename(path)}: its centre (sha256 {d['center_sha256'][:12]}) is not the plan's {want_center_sha[:12]}")
    if want_e is not None and Fraction(d["e"]) != Fraction(want_e): raise Refused(f"{os.path.basename(path)}: e {d['e']} is not the plan's {want_e}")
    for k in ("J", "M", "J0"):
        if want is not None and str(d[k]) != str(want[k]): raise Refused(f"{os.path.basename(path)}: {k} {d[k]} is not the plan's {want[k]}")
    return d


def merge_files(plan, dd, prefix="d"):
    """DEFECTS dict of the plan's nodes from DIR/<prefix><k>.json (id n<k>)"""
    ids, node, rest, files, centers = list(plan["nodes"]), [], [], {}, dict(plan["centers"])
    for i in ids:
        p = os.path.join(dd, f"{prefix}{i[1:]}.json")
        if not os.path.exists(p): raise Refused(f"the defect file of node {i} is missing ({p})")
        d = read_one(p, None if MUTATE == "nocentre" else plan["centers"][i], None if MUTATE == "noe" else plan["e"][i], plan["fixed"])
        node.append(d["block"]); rest.append(d["rest"]); files[i] = sha(p)
    return stamp(dict(kind=KIND_ALL, ids=ids, node=node, rest=rest, files=files, centers=centers, plan_sha256=hashlib.sha256(json.dumps(plan, sort_keys=True).encode()).hexdigest(),
                      fixed={k: plan["fixed"][k] for k in ("J", "M", "J0")}, R_node=max(node), R_rest=max(rest)))


def verify_all(path, plan=None, dd=None, prefix="d"):
    """the merged DEFECTS.json checked again; with plan and dir, every file it names too"""
    d = json.load(open(path))
    if d.get("kind") != KIND_ALL: raise Refused(f"{os.path.basename(path)}: kind {d.get('kind')!r}, not {KIND_ALL}")
    if d.get("body_sha256") != body_sha(d): raise Refused(f"{os.path.basename(path)}: its body hash does not match (an edited file)")
    if len(d["node"]) != len(d["ids"]) or len(d["rest"]) != len(d["ids"]) or d["R_node"] != max(d["node"]) or d["R_rest"] != max(d["rest"]): raise Refused(f"{os.path.basename(path)}: the lists do not agree")
    if plan is not None:
        if d["ids"] != list(plan["nodes"]) or d["centers"] != plan["centers"]: raise Refused(f"{os.path.basename(path)}: not the plan's nodes or centres")
        if d["plan_sha256"] != hashlib.sha256(json.dumps(plan, sort_keys=True).encode()).hexdigest(): raise Refused(f"{os.path.basename(path)}: another plan")
    if dd is not None:
        for i in d["ids"]:
            p = os.path.join(dd, f"{prefix}{i[1:]}.json")
            if not os.path.exists(p): raise Refused(f"the defect file of node {i} is missing ({p})")
            if sha(p) != d["files"][i]: raise Refused(f"the defect file of node {i} changed since the merge")
            x = read_one(p, d["centers"][i])
            if x["block"] != d["node"][d["ids"].index(i)] or x["rest"] != d["rest"][d["ids"].index(i)]: raise Refused(f"node {i}: the merged numbers are not the file's")
    return d


def check_files(center_files, d, label=""):
    """the centre files (id -> path) are the ones the merged defects name"""
    for i, p in center_files.items():
        if sha(p) != d["centers"].get(i): raise Refused(f"{label}the centre file of node {i} ({os.path.basename(p)}) is not the one its defect bound was made for")


def check():
    import shutil
    import tempfile
    bad = []
    def ok(name, c, v=""):
        print(("ok   " if c else "FAIL ") + name, v, flush=True)
        if not c: bad.append(name)
    def refused(name, fn):
        try: fn(); ok(name, False, "accepted")
        except Refused as err: ok(name, True, "refused: " + str(err)[:110])
    t, orig = patched_source(Fraction(1, 110)); ok("the three literals of 1/98 are replaced", t.count("arb(1) / 98") == 0 and "_EN, _ED = 1, 110" in t)
    tmp = tempfile.mkdtemp(); fx = dict(kind=KIND, center="c.npz", center_sha256="a" * 64, e="1/110", J=8, M=5, J0=45, block=1e-15, rest=3e-16)
    plan = dict(nodes=["n0", "n1"], e={"n0": "1/110", "n1": "1/120"}, centers={"n0": "a" * 64, "n1": "b" * 64}, fixed=dict(rho="1/25", J=8, M=5, M2=11, Lm=40, N1=20, J0=45), box=["1/120", "1/110"])
    def put(i, **kw):
        d = stamp(dict(fx, **kw)); json.dump(d, open(os.path.join(tmp, f"d{i}.json"), "w")); return d
    put(0); put(1, center_sha256="b" * 64, e="1/120", block=2e-15)
    m = merge_files(plan, tmp); mp = os.path.join(tmp, "m.json"); json.dump(m, open(mp, "w")); ok("two files merge and verify", m["R_node"] == 2e-15 and m["R_rest"] == 3e-16 and verify_all(mp, plan, tmp)["ids"] == plan["nodes"], f"R_node {m['R_node']}")
    refused("a missing file", lambda: merge_files(dict(plan, nodes=["n0", "n1", "n2"], centers=dict(plan["centers"], n2="c" * 64), e=dict(plan["e"], n2="1/130")), tmp))
    put(1, center_sha256="c" * 64, e="1/120"); refused("a foreign file (another node's centre)", lambda: merge_files(plan, tmp)); put(1, center_sha256="b" * 64, e="1/120", block=2e-15)
    put(1, center_sha256="b" * 64, e="1/121"); refused("a file at another e", lambda: merge_files(plan, tmp)); put(1, center_sha256="b" * 64, e="1/120", block=2e-15)
    p = os.path.join(tmp, "d1.json"); d = json.load(open(p)); d["block"] = 1e-17; json.dump(d, open(p, "w")); refused("a tampered file (block edited)", lambda: merge_files(plan, tmp)); put(1, center_sha256="b" * 64, e="1/120", block=2e-15)
    put(1, center_sha256="b" * 64, e="1/120", J=9); refused("a file made at another J", lambda: merge_files(plan, tmp)); put(1, center_sha256="b" * 64, e="1/120", block=2e-15)
    put(1, center_sha256="b" * 64, e="1/120", block=float("nan")); refused("a block that is not a number", lambda: merge_files(plan, tmp)); put(1, center_sha256="b" * 64, e="1/120", block=2e-15)
    mm = json.load(open(mp)); mm["node"][0] = 1e-18; json.dump(mm, open(mp, "w")); refused("a merged file with an edited list", lambda: verify_all(mp, plan, tmp))
    json.dump(m, open(mp, "w")); put(0, block=1e-16); refused("a node file changed after the merge", lambda: verify_all(mp, plan, tmp)); put(0)
    open(os.path.join(tmp, "c0.npz"), "wb").write(b"x"); refused("a centre file that is not the one the bound was made for", lambda: check_files({"n0": os.path.join(tmp, "c0.npz")}, m))
    if "center" in KW:
        o = dict(J=int(KW.get("J", 45)), M=int(KW.get("M", 5)), L=int(KW.get("L", 40)), J0=45, Lm=int(KW.get("Lm", 40)), a=0.02); b, _ = bound_of(os.path.abspath(KW["center"]), KW["fields"], KW["fields_x"], o, os.path.join(tmp, "b.json"))
        good = MUTATE != "nofix"; ok("a solved centre has a small defect at its own e", b["block"] < 1e-9, f"block {b['block']:.3e} rest {b['rest']:.3e} (e {float(center_e(KW['center']))!r})")
        ok("the bound is a number at that e", 0 < b["block"] < 1, f"{good=}")
    shutil.rmtree(tmp); print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    cmd = POS[0] if POS else "check"
    try:
        if cmd == "check": sys.exit(check())
        if cmd == "run": sys.exit(run())
        if cmd == "node": sys.exit(node())
        if cmd == "merge":
            plan = json.load(open(KW["plan"])); d = merge_files(plan, KW["dir"], KW.get("prefix", "d")); json.dump(d, open(KW["out"], "w"), indent=1)
            print(f"{len(d['ids'])} nodes: R_node {d['R_node']:.4e}, R_rest {d['R_rest']:.4e} -> {KW['out']}"); sys.exit(0)
        if cmd == "verify":
            plan = json.load(open(KW["plan"])) if "plan" in KW else None; d = verify_all(POS[1], plan, KW.get("dir"), KW.get("prefix", "d"))
            print(f"ok: {len(d['ids'])} nodes, R_node {d['R_node']:.4e}, R_rest {d['R_rest']:.4e}"); sys.exit(0)
    except Refused as err:
        print("REFUSED:", err); sys.exit(1)
    print(__doc__); sys.exit(2)
