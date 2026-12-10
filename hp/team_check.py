#!/usr/bin/env python3
"""The horizon series' team (multishoot's team::Team, HP_TEAM=1) against rayon's scopes (HP_TEAM=0), bit for bit: form
S's residual in quad- and octo-double at a stored state.

    cd hp && python3 team_check.py [--state=STATE.npz] [--threads=4] [--mutate=ulp]

Bits: the team computes nothing itself. Each of its jobs is one lane vector of a horizon sum, of a solve's residual or
of a d/dtau, formed by the function that forms that lane vector on the serial path (Prod::sum_lane, DMat::apply_lane),
so the residuals must be the same bytes. HP_TEAM is read once per process, so each setting runs in a child process
(HP_TEAM, HP_TEAM_SPIN_US and HP_TRACE set there, the rest of the environment as given) that writes its residuals to an
npz. The trace's hz_sum count tells the paths apart: rayon's path counts one call per sum, the team one per lane vector
of each sum, so the team's run must count more, or the team did not run (one helper or more needs --threads 2 or more).
HP_TEAM_SPIN_US is 0 in one more team run, whose helpers park after every job, so the bits are checked with both waits.
State: I1087-mm5/D263/jump/jump_s_D263.0000.npz of the raw-data repository (--state): form S at D 263, M 32, ks 412, the
Moebius horizon variable (hmob 8), eight parts; the quad-double residual reads its leading four.
Control (--mutate=ulp, must make the check fail): the team's runs read the state with the first entry of m_h moved by
one ulp of its leading part.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STATE = os.path.join(HERE, "../../choptuik-large-d-raw/I1087-mm5/D263/jump/jump_s_D263.0000.npz")


def child(state, threads, mutate, out):
    """the residuals of one setting, written to out"""
    sys.path.insert(0, HERE)
    import form_s
    from octo_corrector import load_o
    z8, meta = load_o(state)
    z8 = [np.array(p, dtype=float) for p in z8]
    M, nodes = int(meta["M"]), list(meta["nodes"])
    if mutate:
        o = 2 * M + 3 * M * len(nodes)
        z8[0][o] = np.nextafter(z8[0][o], np.inf)
    s = form_s.make_solver_s(meta["D"], M, nodes, kt=int(meta.get("kt", 36)), kc=int(meta["kc"]), ks=int(meta["ks"]),
                             threads=threads, kfreeze=meta.get("kfreeze"), segs=meta.get("segs"),
                             mob=float(meta.get("hmob", 0.0)))
    fo = s.residual_s([np.ascontiguousarray(p) for p in z8], 0)
    fq = s.residual_s([np.ascontiguousarray(p) for p in z8[:4]], 0)
    np.savez(out, od=np.array([np.asarray(f) for f in fo]), qd=np.array([np.asarray(f) for f in fq]))


def hz_sum_calls(trace):
    """the hz_sum calls over the trace's residuals"""
    n = 0
    with open(trace) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[0] == "A" and p[1] == "hz_sum":
                n += int(p[2])
    return n


def run(name, state, threads, team, spin, mutate, tmp):
    out, trace = os.path.join(tmp, f"{name}.npz"), os.path.join(tmp, f"{name}.trace")
    env = dict(os.environ, HP_TEAM=team, HP_TRACE=trace)
    if spin is not None:
        env["HP_TEAM_SPIN_US"] = spin
    cmd = [sys.executable, __file__, "--child", out, "--state", state, "--threads", str(threads)] + (["--ulp"] if mutate else [])
    r = subprocess.run(cmd, env=env, capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"team_check: the {name} run failed:\n{r.stdout}{r.stderr}")
    d = np.load(out)
    return {k: d[k] for k in ("od", "qd")}, hz_sum_calls(trace)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--state", default=STATE)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mutate", default="", choices=["", "ulp"])
    ap.add_argument("--child", default="")
    ap.add_argument("--ulp", action="store_true")
    a = ap.parse_args()
    if a.child:
        child(a.state, a.threads, a.ulp, a.child)
        return
    if not os.path.exists(a.state):
        sys.exit(f"team_check: no state {a.state}; clone the raw-data repository beside this checkout")
    if a.threads < 2:
        sys.exit("team_check: the team needs --threads 2 or more")
    with tempfile.TemporaryDirectory() as tmp:
        base, n0 = run("rayon", a.state, a.threads, "0", None, False, tmp)
        runs = [("team", None), ("team_spin0", "0")]
        bad = []
        for name, spin in runs:
            res, n1 = run(name, a.state, a.threads, "1", spin, a.mutate == "ulp", tmp)
            line = [f"{name}: hz_sum calls {n1} (rayon's {n0})"]
            if not n1 > n0:
                bad.append(f"{name}: the team did not run (hz_sum calls {n1}, rayon's {n0})")
            for k in ("od", "qd"):
                same = res[k].tobytes() == base[k].tobytes()
                h = hashlib.sha256(res[k].tobytes()).hexdigest()[:16]
                nd = int(np.sum(np.any(res[k] != base[k], axis=0)))
                line.append(f"{k} {res[k].shape[0]} parts x {res[k].shape[1]}, sha256 {h}, "
                            f"{'bit for bit' if same else f'{nd} entries differ'}")
                if not same:
                    bad.append(f"{name} {k}: {nd} entries differ from rayon's")
            print("; ".join(line), flush=True)
        print(json.dumps(dict(rayon=dict(od=hashlib.sha256(base["od"].tobytes()).hexdigest()[:16],
                                         qd=hashlib.sha256(base["qd"].tobytes()).hexdigest()[:16]))))
    for x in bad:
        print("    " + x)
    if bad:
        print(f"FAIL: {len(bad)} difference(s)" + (f" (control {a.mutate}: fires)" if a.mutate else ""))
        sys.exit(1)
    print("PASS: the team's residuals are rayon's, bit for bit" + (f" (control {a.mutate} did NOT fire)" if a.mutate else ""))
    sys.exit(0)


if __name__ == "__main__":
    main()
