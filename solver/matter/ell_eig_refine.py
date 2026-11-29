#!/usr/bin/env python3
"""A state's strong band refined with the double-double residual (#1115, test R3 of matter/ELL_EIG.md).

lambda_1 of the mode matrix M(z) moves with the state z by about 6.6e8 per unit |dz| at k_c 127, D 23 (#1112 case
(i)), and the states' strong band is pinned only at the float64 rounding of the residual. Here the residual is formed
in double-double (ell_ddm.DDEll's blocks, values only, as i1101_weakdir.py ddres), and the strong band is re-solved
by chord steps on a stored SVD (strong: s/s_max >= 1e-5; the weak and null coordinates are kept, as
i1101_weakdir.py chord keeps them):
    z <- z - V_s diag(1/s_s) U_s^T F_dd(z).
The steps stop at the first k >= 1 whose strong part |U_s^T F_dd(z_k)| is above half of the previous one, or after
--maxit steps. Every iterate is saved as OUT_itK.npy with OUT_itK.map.json, which i1101_weakdir.py root reads (its F
is the float64 |F| on the map, the check root makes; F_dd and the band norms are added). z stays float64, so the
strong part of F_dd cannot fall below the rounding of z times |J|.

    python ell_eig_refine.py refine SVD.npz STUB_OR_MAP STATE D OUT [--maxit=6] [--residual=dd|f64]
                                    [--mutate=sgn]
        STUB_OR_MAP: a stub record (.jsonl, ell_fastm.load_system) or a chord state's .map.json. --residual=f64 runs
        the same steps on the float64 residual. Exit 0 if the first step lowered the strong part and it fell by 10x
        or more over the steps, or to within 10x of the float64 rounding floor estimate (eps |J| |z|); 1 otherwise;
        3 if the state does not rebuild its saved system. --mutate=sgn adds the step instead of subtracting it and
        must exit 1.
    python ell_eig_refine.py bands SVD.npz BASE.npy NAME=STATE.npy ...
        V^T (z - z_base) by band (strong, weak, null) for each state against BASE.
    python ell_eig_refine.py jac STUB_OR_MAP STATE D OUT.npz
        the residual and the complex-step Jacobian (DSSEll.jacobian, as i1101_weakdir.py jac) of the state on its own
        system; a stub record or a .map.json (i1101_weakdir.py jac takes stub records only). Exit 3 if the state does
        not rebuild its saved system.
    python ell_eig_refine.py svd JAC.npz OUT.npz
        its SVD (U, s, Vt), as i1101_weakdir.py svd.

Reference: the chord (simplified Newton) method with a fixed factorization, e.g. C. T. Kelley, Iterative Methods for
Linear and Nonlinear Equations (SIAM, 1995), ch. 5 *(unverified)*; double-double arithmetic as in ddnp.py."""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

MUTATE = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
NULL_CUT, WEAK_CUT = 1e-11, 1e-5                    # as i1101_weakdir.py


def opts(argv):
    return [a for a in argv if not a.startswith("--")], dict(a[2:].split("=", 1) for a in argv
                                                             if a.startswith("--") and "=" in a)


def load(src, st, D):
    """(S, z, meta, same, msg): the system of a stub record or a chord state's .map.json, with the fields a .map.json
    needs (kc, kappa, u0, Ks, rk, steps_map)"""
    from dss_ell import DSSEll, NODES_STD
    z = np.load(st)
    if src.endswith(".map.json"):
        meta = json.load(open(src))
        S = DSSEll(kc=meta["kc"], nodes=NODES_STD, n=D - 2, ell=1, Delta_ref=z[-1], Ks=meta["Ks"], u0=meta["u0"],
                   rk=meta["rk"])
        S.freeze_from(z, meta["kappa"])
        keys = {str(k): k for k in S.steps_map}
        S.steps_map = {keys[k]: v for k, v in meta["steps_map"].items()}
        F = f64norm(S, z)
        same = abs(F - meta["F"]) <= 1e-2 * meta["F"]
        msg = f"{os.path.basename(st)}: map {meta['map']}, {sum(S.steps_map.values())} steps, |F| {F:.10e} " \
              f"(saved {meta['F']:.10e})"
        meta = dict(meta)
    else:
        from ell_fastm import load_system
        S, z, rec, same, msg = load_system(src, st, D)
        meta = dict(D=D, kc=rec["kc"], kappa=rec["kappa"], u0=rec["u0"], Ks=rec["Ks"], rk=rec.get("rk", 1),
                    map=f"record {os.path.basename(src)}")
    meta["steps_map"] = {str(k): int(v) for k, v in S.steps_map.items()}
    meta["steps"] = int(sum(S.steps_map.values()))
    return S, z, meta, same, msg


def f64res(S, z):
    with np.errstate(all="ignore"):
        return S.residual(z[None, :])[0]


def f64norm(S, z):
    return float(np.linalg.norm(f64res(S, z)))


class DDRes:
    """the residual with every shooting block's end state in double-double (ell_ddm.DDEll.block on values only); the
    phase row is exact in float64"""

    def __init__(self, S):
        import ell_ddm
        import ddnp as dd
        self.S = S
        self.E = ell_ddm.DDEll(S)
        self.E.lam = 0.0

        def inputs(X, sizes, pars):
            out, k = [], 0
            for sz in sizes:
                out.append(ell_ddm.DT(dd.R(X[None, k:k + sz].copy()), None))
                k += sz
            return out
        self.E._inputs = inputs

    def __call__(self, z):
        S = self.S
        sizes, K, L = S.layout()
        blocks, offs = S._block_list()
        blk = 3 * S.n_odd + 2 * S.n_even
        node0 = offs[2]
        self.E.om = 2 * np.pi / z[-1]
        F = f64res(S, z)
        Fdd = np.zeros_like(F)
        for b, (c0, nf, fun, tgt) in enumerate(blocks):
            out = self.E.block(b, z[c0:c0 + nf])
            h = np.concatenate([x.v.h[0] for x in out])
            lo = np.concatenate([x.v.l[0] for x in out])
            t0 = node0 + blk * tgt
            Fdd[b * blk:(b + 1) * blk] = (h - z[t0:t0 + blk]) + lo
        Fdd[-1] = F[-1]
        return Fdd, F


def bands(s):
    r = s / s[0]
    return np.where(r >= WEAK_CUT)[0], np.where((r >= NULL_CUT) & (r < WEAK_CUT))[0], np.where(r < NULL_CUT)[0]


def refinecmd(argv):
    args, o = opts(argv)
    svdf, src, st, D, outp = args[0], args[1], args[2], float(args[3]), args[4]
    maxit = int(o.get("maxit", 6))
    kind = o.get("residual", "dd")
    S, z, meta, same, msg = load(src, st, D)
    print(msg + (": the saved system" if same else ": NOT the saved system"), flush=True)
    if not same:
        return 3
    t0 = time.time()
    sd = np.load(svdf)
    U, s, Vt = sd["U"], sd["s"], sd["Vt"]
    ist, iwk, inl = bands(s)
    Us, ss, Vs = U[:, ist], s[ist], Vt[ist]
    print(f"SVD {os.path.basename(svdf)}: {len(s)} values, strong {len(ist)}, weak {len(iwk)}, null {len(inl)} "
          f"(loaded in {time.time() - t0:.0f} s); residual {kind}" + (f"  [MUTATION {MUTATE}]" if MUTATE else ""),
          flush=True)
    floor = float(np.finfo(float).eps * s[0] * np.linalg.norm(z))
    R = DDRes(S) if kind == "dd" else None
    z0 = z.copy()
    hist = []
    base = outp[:-4] if outp.endswith(".npy") else outp
    for it in range(maxit + 1):
        t1 = time.time()
        if R is not None:
            F, F64 = R(z)
        else:
            F64 = f64res(S, z)
            F = F64
        a = U.T @ F
        rec = dict(it=it, F64=float(np.linalg.norm(F64)), F=float(np.linalg.norm(F)), strong=float(np.linalg.norm(a[ist])),
                   weak=float(np.linalg.norm(a[iwk])), null=float(np.linalg.norm(a[inl])),
                   U_w_F=[float(v) for v in a[iwk][:4]], Delta=float(z[-1]), sec=round(time.time() - t1, 1))
        dz = Vt @ (z - z0)
        rec.update(dz_strong=float(np.linalg.norm(dz[ist])), dz_weak=float(np.linalg.norm(dz[iwk])),
                   dz_null=float(np.linalg.norm(dz[inl])))
        hist.append(rec)
        fn = f"{base}_it{it}.npy"
        np.save(fn, z)
        m = dict(meta, map=meta.get("map", ""), F=rec["F64"], F_kind=kind, F_res=rec["F"], bands=rec,
                 Delta=float(z[-1]), src=os.path.basename(st), refine_it=it)
        json.dump(m, open(fn.replace(".npy", ".map.json"), "w"), indent=1)
        print(f"it {it}: |F64| {rec['F64']:.4e} |F_{kind}| {rec['F']:.4e} = strong {rec['strong']:.3e} + weak "
              f"{rec['weak']:.3e} + null {rec['null']:.3e}; z - z0 by band: strong {rec['dz_strong']:.3e} weak "
              f"{rec['dz_weak']:.3e} null {rec['dz_null']:.3e}; Delta {z[-1]:.15f} ({rec['sec']} s); {fn}", flush=True)
        if it >= 1 and rec["strong"] > 0.5 * hist[-2]["strong"]:
            print(f"stop: the strong part fell by less than 2x at it {it}; refined state it {it - 1}, one more step "
                  f"it {it}", flush=True)
            break
        if it == maxit:
            print(f"stop: maxit {maxit}", flush=True)
            break
        step = Vs.T @ ((Us.T @ F) / ss)
        z = z + step if MUTATE == "sgn" else z - step
    fell = hist[0]["strong"] / max(min(h["strong"] for h in hist), 1e-300)
    at_floor = min(h["strong"] for h in hist) <= 10 * floor
    first = len(hist) > 1 and hist[1]["strong"] < hist[0]["strong"]   # the first step must lower it (sgn fails here)
    ok = first and (fell >= 10 or at_floor)
    print(f"strong part: {hist[0]['strong']:.3e} -> {min(h['strong'] for h in hist):.3e} (fell {fell:.1f}x; rounding "
          f"floor estimate eps |J| |z| = {floor:.1e}): {'OK' if ok else 'BAD'}", flush=True)
    json.dump(dict(kind=kind, svd=os.path.basename(svdf), src=os.path.basename(st), hist=hist, floor=floor, ok=ok),
              open(f"{base}_hist.json", "w"), indent=1)
    return 0 if ok else 1


def bandscmd(argv):
    args, o = opts(argv)
    sd = np.load(args[0])
    s, Vt = sd["s"], sd["Vt"]
    ist, iwk, inl = bands(s)
    zb = np.load(args[1])
    for spec in args[2:]:
        name, fn = spec.split("=", 1)
        d = Vt @ (np.load(fn) - zb)
        print(f"{name} - base: |dz| {np.linalg.norm(d):.4e} = strong {np.linalg.norm(d[ist]):.3e} + weak "
              f"{np.linalg.norm(d[iwk]):.3e} + null {np.linalg.norm(d[inl]):.3e}; dDelta {np.load(fn)[-1] - zb[-1]:+.3e}",
              flush=True)
    return 0


def jaccmd(argv):
    args, o = opts(argv)
    src, st, D, outp = args[0], args[1], float(args[2]), args[3]
    S, z, meta, same, msg = load(src, st, D)
    print(msg + (": the saved system" if same else ": NOT the saved system"), flush=True)
    if not same:
        return 3
    t0 = time.time()
    F, J = S.jacobian(z)
    np.savez(outp, F=F, J=J, z=z)
    print(json.dumps(dict(out=outp, F=float(np.linalg.norm(F)), J_shape=list(J.shape), seconds=round(time.time() - t0, 1),
                          steps=meta["steps"])), flush=True)
    return 0


def svdcmd(argv):
    args, o = opts(argv)
    J = np.load(args[0])["J"]
    t0 = time.time()
    U, s, Vt = np.linalg.svd(J)
    np.savez(args[1], U=U, s=s, Vt=Vt)
    print(f"svd {J.shape}: {time.time() - t0:.1f} s, s_max {s[0]:.6e}, s_min {s[-1]:.3e}", flush=True)
    return 0


if __name__ == "__main__":
    cmd = sys.argv[1]
    sys.exit({"refine": refinecmd, "bands": bandscmd, "jac": jaccmd, "svd": svdcmd}[cmd](sys.argv[2:]))
