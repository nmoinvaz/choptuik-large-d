#!/usr/bin/env python3
"""Form S's exact Jacobian-vector product (Solver.jvp_s: multishoot's Shooting::jvp, one dual pass per block; #1117)
against form S's exact Jacobian (jacobian_s) at a stored state, in double- and quad-double:
- for one unknown j of each group of the layout (p1, c0, the first and last node's p, m and c, m_h, Delta),
  max_i |jvp_s(z, e_j)_i - J_ij| / max_i |J_ij|;
- for a pseudo-random v (entries in (-1, 1), f64), max_i |jvp_s(z, v)_i - (J v)_i| / max_i sum_j |J_ij v_j|, with
  J v summed at 80 digits from all of J's parts;
- jvp_s's residual against residual_s's (reported, no bar).

    python3 jvp_s_check.py STATE.npz [--kfreeze 13] [--threads 2] [--parts 2,4] [--bar2 1e-28] [--bar4 1e-58]
        [--mutate 0|58]

Exit 1 when a difference is above its precision's bar. Control: --mutate 58 (form_s.rs FS_MUT_JVP_DELTA: v's Delta
entry not seeded) must fail, on the Delta column and on the random v. Run with the form-S environment of the runs
(HP_EXACT_RECIP, HP_EXACT_DMAT, HP_HORIZON_RELAXED as they were set).
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402


def opts(argv, d):
    o, pos = dict(d), []
    i = 0
    while i < len(argv):
        a = argv[i]
        if a.startswith("--"):
            k, v = (a[2:].split("=", 1) if "=" in a else (a[2:], argv[i + 1]))
            i += 0 if "=" in a else 1
            o[k] = v
        else:
            pos.append(a)
        i += 1
    return pos, o


def exact_jv(J, v, dps=80):
    """J v at dps digits from all of J's part arrays (each (n, n)) and the f64 v, with sum_j |J_ij v_j| per row"""
    n = len(v)
    out, scale = [], []
    with mp.workdps(dps):
        vm = [mp.mpf(float(x)) for x in v]
        for i in range(n):
            acc = mp.fsum(mp.mpf(float(J[q][i, j])) * vm[j] for q in range(len(J)) for j in range(n) if J[q][i, j] != 0)
            out.append(acc)
            scale.append(float(np.abs(np.asarray(J[0][i])) @ np.abs(v)))
    return out, scale


def main():
    from form_s import groups_s, make_solver_s
    from octo_corrector import load_o
    pos, o = opts(sys.argv[1:], dict(kfreeze="13", threads="2", parts="2,4", bar2="1e-28", bar4="1e-58", mutate="0"))
    z8, meta = load_o(pos[0])
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    s = make_solver_s(D, M, nodes, kt=meta.get("kt", 36), kc=meta["kc"], ks=meta["ks"], threads=int(o["threads"]),
                      kfreeze=int(o["kfreeze"]), segs=meta["segs"], mob=meta.get("hmob", 0.0))
    if not hasattr(s, "jvp_s"):
        raise SystemExit("this hpkernel has no jvp_s (#1117); build wip/i1117-jvp-s")
    L = s.size_s
    mu = int(o["mutate"])
    g = groups_s(M, K)
    cols = dict(p1=g["p1"].start, c0=g["c0"].start + 1, mh=g["mh"].start + 1, Delta=L - 1)
    for f in "pmc":
        cols[f"n0{f}"] = g[f"n0{f}"].start + 2
        cols[f"n{K - 1}{f}"] = g[f"n{K - 1}{f}"].start + 3
    rng = np.random.default_rng(1117)
    v = rng.uniform(-1.0, 1.0, L)
    bad = False
    print(f"jvp_s check at {os.path.basename(pos[0])}: D {meta['D_str']}, M {M}, L {L}, kfreeze {o['kfreeze']}, "
          f"mutate {mu}", flush=True)
    for npart in [int(x) for x in o["parts"].split(",")]:
        zp = [np.ascontiguousarray(z8[q]) for q in range(npart)]
        t0 = time.time()
        J = [np.asarray(a) for a in s.jacobian_s(zp, 0)]
        tj = time.time() - t0
        t0 = time.time()
        F = s.residual_s(zp, 0)
        tr = time.time() - t0
        bar = float(o[f"bar{npart}"])
        errs, tjv = {}, []
        for nm, j in cols.items():
            e = [np.zeros(L) for _ in range(npart)]
            e[0][j] = 1.0
            t0 = time.time()
            out = s.jvp_s(zp, e, mu)
            tjv.append(time.time() - t0)
            jv = out[:npart]
            with mp.workdps(80):
                d = [abs(mp.fsum(mp.mpf(float(jv[q][i])) for q in range(npart))
                         - mp.fsum(mp.mpf(float(J[q][i, j])) for q in range(npart))) for i in range(L)]
            sc = float(np.abs(J[0][:, j]).max())
            errs[nm] = float(max(d)) / sc if sc > 0 else float(max(d))
        vp = [v] + [np.zeros(L) for _ in range(npart - 1)]
        t0 = time.time()
        out = s.jvp_s(zp, vp, mu)
        tjv.append(time.time() - t0)
        ref, scale = exact_jv(J, v)
        with mp.workdps(80):
            dv = [float(abs(mp.fsum(mp.mpf(float(out[q][i])) for q in range(npart)) - ref[i])) / scale[i]
                  if scale[i] > 0 else 0.0 for i in range(L)]
        errs["random v"] = max(dv)
        Fj = out[npart:]
        dF = float(np.abs((np.asarray(Fj[0]) - np.asarray(F[0])) + (np.asarray(Fj[1]) - np.asarray(F[1]))).max())
        bits = all(np.array_equal(np.asarray(Fj[q]), np.asarray(F[q])) for q in range(npart))
        worst = max(errs.values())
        ok = worst <= bar
        bad = bad or not ok
        print(f"  {npart} parts: Jacobian {tj:.1f} s, residual {tr:.1f} s, jvp_s {np.mean(tjv):.2f} s each; worst "
              f"{worst:.2e} against {bar:g}: {'PASS' if ok else 'FAIL'}", flush=True)
        print("    " + ", ".join(f"{k} {x:.1e}" for k, x in errs.items()), flush=True)
        print(f"    jvp_s's residual against residual_s: max |dF| {dF:.1e}, {'bit for bit' if bits else 'not bitwise'}",
              flush=True)
    print(f"jvp_s check {'FAIL' if bad else 'PASS'}{' (control, mutate ' + str(mu) + ')' if mu else ''}", flush=True)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
