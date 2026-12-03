#!/usr/bin/env python3
"""#1154 amendment 6 (c): the bit check that adding M 8 to form S's sizes (hp/src/python.rs fs_sizes) changes nothing
else. Form S's residual (residual_s) of one stored M 32 state on its own system (nodes, Taylor steps, kt, kc, ks,
kfreeze and Moebius horizon of its meta; one thread) in double-, quad- and octo-double, written with a sha256 of each
residual's bytes; then the same with one z entry moved by one ulp (the control, which must change every precision's
hash). Run once on the kernel before the change and once after; compare must find every hash equal, and the control's
hashes different from the state's.

    python3 fs_bits.py run --state=STATE.npz --out=bits_<tag>.json [--entry=-1]
    python3 fs_bits.py compare BEFORE.json AFTER.json
"""
import hashlib
import json
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np  # noqa: E402


def sha(F):
    h = hashlib.sha256()
    for p in F:
        h.update(np.ascontiguousarray(np.asarray(p, dtype=np.float64)).tobytes())
    return h.hexdigest()


def cmd_run(argv):
    import mpmath as mp
    import hpkernel
    import form_s as FS
    from octo_corrector import load_o
    o = dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))
    z8, meta = load_o(o["state"])
    M, nodes = int(meta["M"]), list(meta["nodes"])
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    s = FS.make_solver_s(D, M, nodes, kt=int(meta.get("kt", 36)), kc=int(meta["kc"]), ks=int(meta["ks"]), threads=1,
                         kfreeze=meta.get("kfreeze"), segs=meta["segs"], mob=float(meta.get("hmob", 0.0) or 0.0))
    e = int(o.get("entry", "-1"))
    zc = [np.array(p, dtype=float) for p in z8]
    zc[0][e] = np.nextafter(zc[0][e], np.inf)
    out = dict(state=os.path.basename(o["state"]), M=M, D=meta["D_str"], kfreeze=meta.get("kfreeze"), entry=e,
               hpkernel=hpkernel.__file__, isa=hpkernel.isa(), utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
    for name, z in (("state", z8), ("control", zc)):
        for npart, prec in ((2, "dd"), (4, "qd"), (8, "od")):
            t0 = time.time()
            F = s.residual_s([np.ascontiguousarray(z[q]) for q in range(npart)], 0)
            v = np.asarray(F[0]) + np.asarray(F[1])
            out["%s_%s" % (name, prec)] = dict(sha256=sha(F), maxF=float(np.abs(v).max()), s=round(time.time() - t0, 1))
            print("%s %s: sha256 %s, max|F| %.3e, %.1f s" % (name, prec, out["%s_%s" % (name, prec)]["sha256"][:16],
                                                           out["%s_%s" % (name, prec)]["maxF"], time.time() - t0), flush=True)
    json.dump(out, open(o["out"], "w"), indent=1)
    print("wrote %s (hpkernel %s, %s)" % (o["out"], hpkernel.__file__, hpkernel.isa()))
    return 0


def cmd_compare(argv):
    a, b = (json.load(open(p)) for p in argv[:2])
    ok = True
    for prec in ("dd", "qd", "od"):
        same = a["state_" + prec]["sha256"] == b["state_" + prec]["sha256"]
        fires = all(x["control_" + prec]["sha256"] != x["state_" + prec]["sha256"] for x in (a, b))
        ok &= same and fires
        print("%s: before and after %s; control (entry %d one ulp up) %s" % (
            prec, "EQUAL bit for bit" if same else "DIFFER", a["entry"], "changes the residual in both builds" if fires
            else "DOES NOT change the residual"))
    print("bit check: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(dict(run=cmd_run, compare=cmd_compare)[sys.argv[1]](sys.argv[2:]))
