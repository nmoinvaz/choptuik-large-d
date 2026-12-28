#!/usr/bin/env python3
"""far_box_close_files.py: far_box_close.py box on centre files that already exist (#89, proof/A_far_box.md 5.13)

    far_box_close_files.py box --dir=DIR [--prefix=r] --defects=DEFECTS.json --ea= --eb= --N= [the options of far_box_close.py box, --start= and --tmp= as there]
    far_box_close_files.py planted --dir=DIR [--prefix=r] --N= --block= --rest= --out=DEFECTS.json   one defect file per centre file with these numbers (a control, not a bound), merged
    far_box_close_files.py check [--mutate=wrong_e|nogate]   the piece reads the files and refuses a file at another e; the defect gate refuses a missing, foreign or tampered DEFECTS.json

far_box_close.py box makes its own centre at each node by Newton from --start. Here the piece reads DIR/<prefix><k>.npz (prefix r, the refined files; c for the unrefined) instead (k = 0 at the top, far_box_centre.py's numbering: the node i of
the piece, ascending in e, is the file N - 1 - i), so the closing, the nodes' jobs (far_box_job.py, which read the same files) and the box polynomial use one set of centres. A file
whose e is not the node's double is refused.

R_NODE and R_REST come from DEFECTS.json (far_box_defect.py merge: the 200-bit bound of each node's refined centre). The box refuses to run without it, and refuses one that is
edited, that names other centre files than the ones in DIR, or that lists other nodes than the piece's. `--scale=F` multiplies the closing's a_dag, c and d_N by F (a control: the same files must stop closing). `--unmeasured=1` runs the closing on far_box_plan's D 100 values of R_NODE and R_REST
instead (for the dry run and for tests): its records say R_unmeasured and far_box_record.py refuses them. The records of --out also carry the sha256 of DEFECTS.json. Run from solver/inner_conv."""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--")); POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate") if KW.get("mutate") in ("wrong_e", "nogate") else None
PREFIX = KW.get("prefix", "r")
sys.argv = [a for a in sys.argv if not a.startswith(("--dir=", "--prefix=")) and a not in ("--mutate=wrong_e", "--mutate=nogate", "--unmeasured=1") and not a.startswith("--scale=")]
UNMEASURED = KW.get("unmeasured") == "1"
import far_box_plan as bp  # noqa: E402


class FilePiece(bp.Piece):
    def run(s, sink):
        for i, e in enumerate(s.es):
            k = s.N - 1 - i; f = os.path.join(KW["dir"], f"{PREFIX}{k}.npz"); z = np.load(f); ez = float(z["e"]) + (1e-12 if MUTATE == "wrong_e" else 0.0)
            if ez != float(e): raise SystemExit(f"{f}: e {ez!r} is not node {k}'s {float(e)!r}")
            sink("node", i, f, float(e), float("nan"), 0.0)


def defects_gate(dd, d, N, prefix, defects=None, unmeasured=False, plain=False):
    """the sha256 of the verified DEFECTS.json, or None when the closing runs on far_box_plan's D 100 values by --unmeasured=1; SystemExit when it must not run"""
    if defects is None:
        if unmeasured or MUTATE == "nogate": return None
        raise SystemExit("REFUSED: no --defects=DEFECTS.json (far_box_defect.py merge): the closing's R_NODE and R_REST would be far_box_plan's D 100 values. --unmeasured=1 runs it anyway.")
    import far_box_defect as fd
    try:
        m = fd.verify_all(defects)
        if m["ids"] != [f"n{k}" for k in range(N)]: raise fd.Refused(f"{os.path.basename(defects)} lists nodes {m['ids'][:3]}.. not n0..n{N - 1}")
        fd.check_files({f"n{k}": os.path.join(dd, f"{prefix}{k}.npz") for k in range(N)}, m, f"{os.path.basename(defects)}: ")
        if not plain and MUTATE != "nogate" and not (m.get("code") and m.get("hosts") and m.get("commit")): raise fd.Refused(f"{os.path.basename(defects)} was not made by far_box_defect_join.py (no commit, code or hosts): --plain=1 accepts it for a control")
    except fd.Refused as err: raise SystemExit(f"REFUSED: {err}")
    return fd.sha(defects)


def planted(dd, N, prefix, block, rest, out):
    """DEFECTS.json of N defect files that hold block and rest as given, one for each centre file DIR/<prefix><k>.npz (a control that closes on stored numbers; not a bound of anything)"""
    import json
    import far_box_defect as fd
    plan = dict(nodes=[f"n{k}" for k in range(N)], e={}, centers={}, fixed=dict(rho="1/25", J=0, M=0, J0=0))
    for k in range(N):
        f = os.path.join(dd, f"{prefix}{k}.npz"); e = str(fd.center_e(f)); plan["e"][f"n{k}"] = e; plan["centers"][f"n{k}"] = fd.sha(f)
        json.dump(fd.stamp(dict(kind=fd.KIND, center=os.path.basename(f), center_sha256=fd.sha(f), e=e, J=0, M=0, J0=0, block=block, rest=rest, planted=True)), open(os.path.join(dd, f"d{k}.json"), "w"))
    json.dump(fd.merge_files(plan, dd), open(out, "w"), indent=1); return out


def stamp_out(path, sha256):
    """DEFECTS.json's sha256 (or the unmeasured flag) in every record of the --out jsonl and in each of its variants"""
    import json
    lines = [json.loads(v) for v in open(path) if v.strip()]
    for r in lines:
        r.update(defects_sha256=sha256, R_unmeasured=sha256 is None)
        for v in r.get("K", []): v.update(defects_sha256=sha256, R_unmeasured=sha256 is None)
    open(path, "w").write("".join(json.dumps(r) + "\n" for r in lines))


def check():
    import tempfile
    d = tempfile.mkdtemp(); KW["dir"] = d; ea, eb, N = 1 / 173, 1 / 98, 5; es = bp.cheb_nodes_in(ea, eb, N)[0]; bad = []
    for i, e in enumerate(es): np.savez(os.path.join(d, f"r{N - 1 - i}.npz"), M=3, J=2, rho=0.05, e=e, x=np.zeros(3))
    got = []; FilePiece(ea, eb, N, 2, 1, 2, 3, "", d).run(lambda kind, i, f, e, r, dt: got.append((i, os.path.basename(f), e)))
    ok = [g[1] for g in got] == [f"r{N - 1 - i}.npz" for i in range(N)] and [g[2] for g in got] == [float(e) for e in es]
    print(("ok   " if ok else "FAIL ") + "the node i reads r<N-1-i>.npz at its own e", got[:2]); bad += [] if ok else [1]
    try: FilePiece(ea, eb, N, 2, 1, 2, 3, "", d).run(lambda *a: None); print("ok   a file at the node's e is accepted")
    except SystemExit as ex: print("FAIL", ex); bad.append(1)
    np.savez(os.path.join(d, "r2.npz"), M=3, J=2, rho=0.05, e=es[2] * (1 + 1e-12), x=np.zeros(3))
    try: FilePiece(ea, eb, N, 2, 1, 2, 3, "", d).run(lambda *a: None); print("FAIL a file at another e is accepted"); bad.append(1)
    except SystemExit as ex: print("ok   a file at another e is refused:", str(ex)[-60:])
    import json
    import far_box_defect as fd
    plan = dict(nodes=[f"n{k}" for k in range(N)], e={f"n{k}": "1/100" for k in range(N)}, centers={f"n{k}": fd.sha(os.path.join(d, f"r{k}.npz")) for k in range(N)}, fixed=dict(rho="1/25", J=8, M=5, J0=45))
    for k in range(N): fd.json.dump(fd.stamp(dict(kind=fd.KIND, center=f"r{k}.npz", center_sha256=plan["centers"][f"n{k}"], e="1/100", J=8, M=5, J0=45, block=1e-15, rest=3e-16)), open(os.path.join(d, f"d{k}.json"), "w"))
    dp = os.path.join(d, "DEFECTS.json"); json.dump(fd.merge_files(plan, d), open(dp, "w"))
    def gate(**kw):
        try: defects_gate(d, d, N, "r", **dict(dict(plain=True), **kw)); return None
        except SystemExit as ex: return str(ex)
    r = gate(); ok = r is not None and "no --defects" in r; print(("ok   " if ok else "FAIL ") + "no DEFECTS.json is refused:", (r or "accepted")[:70]); bad += [] if ok else [1]
    ok = gate(unmeasured=True) is None; print(("ok   " if ok else "FAIL ") + "--unmeasured=1 lets it run"); bad += [] if ok else [1]
    r = gate(defects=dp); ok = r is None; print(("ok   " if ok else "FAIL ") + "a DEFECTS.json of these centres is accepted", r or ""); bad += [] if ok else [1]
    r = gate(defects=dp, plain=False); ok = r is not None and "far_box_defect_join" in r; print(("ok   " if ok else "FAIL ") + "a plain DEFECTS.json (no commit, code, hosts) is refused:", (r or "accepted")[:80]); bad += [] if ok else [1]
    mj = json.load(open(dp)); mj.pop("body_sha256"); dj = os.path.join(d, "DEFECTS_join.json"); json.dump(fd.stamp(dict(mj, commit="0" * 40, code=dict(defect="a"), hosts=dict(h=dict(python="3")))), open(dj, "w"))
    r = gate(defects=dj, plain=False); ok = r is None; print(("ok   " if ok else "FAIL ") + "a joined DEFECTS.json is accepted", r or ""); bad += [] if ok else [1]
    np.savez(os.path.join(d, "r3.npz"), M=3, J=2, rho=0.05, e=es[N - 1 - 3], x=np.ones(3))
    r = gate(defects=dp); ok = r is not None and "centre file" in r; print(("ok   " if ok else "FAIL ") + "another centre file than the bound's is refused:", (r or "accepted")[:90]); bad += [] if ok else [1]
    m = json.load(open(dp)); m["R_node"] = 1e-20; json.dump(m, open(dp, "w")); r = gate(defects=dp); ok = r is not None and "body hash" in r; print(("ok   " if ok else "FAIL ") + "an edited DEFECTS.json is refused:", (r or "accepted")[:80]); bad += [] if ok else [1]
    print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    if POS and POS[0] == "check": sys.exit(check())
    if POS and POS[0] == "planted": print("wrote", planted(KW["dir"], int(KW["N"]), PREFIX, float(KW["block"]), float(KW["rest"]), KW["out"])); sys.exit(0)
    if POS and POS[0] == "box":
        import far_box_close as cl
        sha256 = defects_gate(KW["dir"], KW["dir"], int(KW["N"]), PREFIX, KW.get("defects"), UNMEASURED, KW.get("plain") == "1")
        if "scale" in KW:
            f_, cl_closing = float(KW["scale"]), cl.closing
            cl.closing = lambda q, R, *a, **k: cl_closing(dict(q, adag=q["adag"] * f_, c=q["c"] * f_, dN=q["dN"] * f_), R, *a, **k)
        bp.Piece = FilePiece; rc = cl.box()
        if "out" in KW and os.path.exists(KW["out"]): stamp_out(KW["out"], sha256)
        sys.exit(rc)
    print(__doc__); sys.exit(2)
