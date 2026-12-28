#!/usr/bin/env python3
"""far_box_defect_join.py: the merge of defect bounds made on more than one host, with their code and versions checked (#89, proof/A_far_box.md 5.15)

    far_box_defect_join.py host [--out=HOST.json]                                  this host's name and versions (python, numpy, scipy, python-flint, FLINT, multidouble)
    far_box_defect_join.py merge --plan=PLAN.json --dir=DIR --out=DEFECTS.json --commit=GITSHA --hosts=HOSTS.json [--prefix=d]
    far_box_defect_join.py check [--mutate=nocode|nohost|noversion]               planted files; exit 1 when a check fails

far_box_defect.py's merge reads the files' numbers, centres, e, J, M and J0 and does not look at the code that made them or the machine. This merge also demands that
every file's `code` (the sha256 of far_box_defect.py, far_weighted_defect.py and far_box_efix.py as the run read them) is the sha256 of the blob of that file at --commit
(read with git show, not from the working tree), that every file's host is in HOSTS.json (one `host` record per machine, made in the venv that machine runs), and that
the hosts a merge uses have the same versions. The DEFECTS.json it writes carries the commit, the three hashes and the hosts' versions, and is read by
far_box_defect.verify_all like the plain one; far_box_close_files.py refuses one without them. A hash in a file is the file's own word: it is a check against a mix-up of
code or venvs between machines, not against a file written by hand. Run from solver/inner_conv."""
import json
import os
import platform
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import far_box_defect as fd  # noqa: E402

KW, POS, MUTATE = fd.KW, fd.POS, fd.MUTATE
SOURCES = (("defect", "far_box_defect.py"), ("far_weighted_defect", "far_weighted_defect.py"), ("efix", "far_box_efix.py"))


def blob_sha(commit, name):
    import hashlib
    raw = subprocess.run(["git", "show", f"{commit}:solver/inner_conv/{name}"], cwd=HERE, capture_output=True, check=True).stdout
    return hashlib.sha256(raw).hexdigest()


def code_at(commit):
    return {k: blob_sha(commit, n) for k, n in SOURCES}


def host_record():
    import importlib.metadata as md
    import flint
    import numpy
    import scipy
    return dict(host=platform.node(), versions=dict(python=platform.python_version(), numpy=numpy.__version__, scipy=scipy.__version__, python_flint=flint.__version__,
                                                    flint=getattr(flint, "__FLINT_VERSION__", "?"), multidouble=md.version("multidouble")))


def merge(plan, dd, commit, hosts, prefix="d"):
    want = code_at(commit); used = {}
    for i in plan["nodes"]:
        p = os.path.join(dd, f"{prefix}{i[1:]}.json")
        if not os.path.exists(p): raise fd.Refused(f"the defect file of node {i} is missing ({p})")
        d = fd.read_one(p, plan["centers"][i], plan["e"][i], plan["fixed"])
        if MUTATE != "nocode" and d.get("code") != want:
            bad = [k for k in want if (d.get("code") or {}).get(k) != want[k]] if d.get("code") else ["no code field"]; raise fd.Refused(f"{os.path.basename(p)}: made with other code than commit {commit[:9]} ({', '.join(bad)})")
        h = d.get("host")
        if MUTATE != "nohost" and h not in hosts: raise fd.Refused(f"{os.path.basename(p)}: host {h!r} is not in the hosts file ({', '.join(sorted(hosts))})")
        used[h] = hosts.get(h)
    vs = {h: json.dumps(v, sort_keys=True) for h, v in used.items()}
    if MUTATE != "noversion" and len(set(vs.values())) > 1: raise fd.Refused("the hosts have different versions: " + "; ".join(f"{h}: {v}" for h, v in vs.items()))
    m = fd.merge_files(plan, dd, prefix); m.pop("body_sha256", None)
    return fd.stamp(dict(m, commit=commit, code=want, hosts=used, hosts_of_files={i: json.load(open(os.path.join(dd, f"{prefix}{i[1:]}.json")))["host"] for i in plan["nodes"]}))


def check():
    import tempfile
    bad = []
    def ok(name, c, v=""):
        print(("ok   " if c else "FAIL ") + name, v, flush=True)
        if not c: bad.append(name)
    tmp = tempfile.mkdtemp(); commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=HERE, capture_output=True, text=True).stdout.strip(); want = code_at(commit)
    v1 = dict(python="3.14.10", numpy="2.5.4", scipy="1.18.1", python_flint="0.9.0", flint="3.6.0", multidouble="7.2.0")
    hosts = {"hA": v1, "hB": dict(v1)}; plan = dict(nodes=["n0", "n1"], centers=dict(n0="a" * 64, n1="b" * 64), e=dict(n0="1/110", n1="1/120"), fixed=dict(J=8, M=5, J0=45))
    def put(i, host, code=want, **kw):
        d = fd.stamp(dict(kind=fd.KIND, center=f"r{i}.npz", center_sha256=plan["centers"][f"n{i}"], e=plan["e"][f"n{i}"], J=8, M=5, J0=45, block=2e-16, rest=3e-16, code=code, host=host, **kw))
        json.dump(d, open(os.path.join(tmp, f"d{i}.json"), "w"))
    def refused(name, fn, frag):
        try: fn(); ok(name, False, "accepted")
        except fd.Refused as e: ok(name, frag in str(e), "refused: " + str(e)[:110])
    put(0, "hA"); put(1, "hB"); m = merge(plan, tmp, commit, hosts)
    ok("files of two hosts with the commit's code and equal versions merge", m["R_node"] == 2e-16 and m["code"] == want and fd.verify_all.__name__ == "verify_all", f"hosts {sorted(m['hosts'])}")
    json.dump(m, open(os.path.join(tmp, "all.json"), "w")); ok("the merged file is read by far_box_defect.verify_all", fd.verify_all(os.path.join(tmp, "all.json"), plan, tmp)["code"] == want)
    put(1, "hB", code=dict(want, defect="0" * 64)); refused("a file made with other code", lambda: merge(plan, tmp, commit, hosts), "other code than commit")
    put(1, "hB", code=None); refused("a file with no code field", lambda: merge(plan, tmp, commit, hosts), "(no code field)")
    put(1, "hC"); refused("a file from a host not in the hosts file", lambda: merge(plan, tmp, commit, hosts), "not in the hosts file")
    put(1, "hB"); refused("hosts with another python-flint", lambda: merge(plan, tmp, commit, dict(hosts, hB=dict(v1, python_flint="0.8.0"))), "different versions")
    print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    cmd = POS[0] if POS else "check"
    try:
        if cmd == "check": sys.exit(check())
        if cmd == "host":
            r = host_record(); print(json.dumps(r, indent=1))
            if "out" in KW: json.dump(r, open(KW["out"], "w"), indent=1)
            sys.exit(0)
        if cmd == "merge":
            hosts = {h["host"]: h["versions"] for h in json.load(open(KW["hosts"]))}
            d = merge(json.load(open(KW["plan"])), KW["dir"], KW["commit"], hosts, KW.get("prefix", "d")); json.dump(d, open(KW["out"], "w"), indent=1)
            print(f"{len(d['ids'])} nodes from {sorted(d['hosts'])}: R_node {d['R_node']:.4e}, R_rest {d['R_rest']:.4e} -> {KW['out']}"); sys.exit(0)
    except fd.Refused as err:
        print("REFUSED:", err); sys.exit(1)
    print(__doc__); sys.exit(2)
