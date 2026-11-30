"""#1129: Newton in octo-double on the factored form-S system, for planted truth against a converged ladder state.

The factored system has one node, the join at x_j (a node of the source state, the last by default): the centre
series to order kc evaluated at x_j against the node, the Moebius horizon series (A_0, order ks, parameter a) at x_j
against the node, and the phase row; 6M + 1 unknowns (p1, c0, the node's p, m, c, m_h, Delta), omega = 2 pi/Delta with
2 pi in the lane's precision (set_two_pi 1). kfreeze (the state's by default) replaces the horizon block's p rows
above it by pins on p1's harmonics; --freeze_m 1 does the same for its m rows, with pins on m_h's.

The start is the source state's values with Delta moved by --dDelta. Each step is newton_s's (the exact octo-double
Jacobian and its LU), halved while max |F| does not fall; the run stops converged at max |F| <= --tol, or at its floor:
the first accepted step that cuts max |F| by less than 10x. The Delta error bound is gain max |F|, gain = sum
|J^-T e_Delta| from the last LU (a first-order bound, not a rigorous enclosure).

Pass criterion (planted truth), fixed before the runs: the run stops converged or at its floor, its own bound
gain max |F| is at most --budget/100, and |Delta - Delta_ref| <= --budget, where Delta_ref is the source state's Delta
(the sum of its eight parts) and --budget is that state's error bound (D 2e4: kstar.json's bound_after 6.136e-20).
--mutate=flux (form_s.rs FS_MUT_FLUX in every residual and Jacobian) must FAIL.

    python3 factored_solve.py STATE.npz --kc 120 --ks 160 --a 1 --budget 6.136e-20 --out DIR [--tag T] [--node -1]
        [--kfreeze K] [--freeze_m 0] [--two_pi 1] [--dDelta 1e-10] [--tol 1e-62] [--it 12] [--halvings 6]
        [--threads 2] [--mutate=flux]

Writes DIR/T.jsonl (one record per step), DIR/T.npz (the final state, eight parts) and DIR/T.json (the summary).
Exit status 1 when the criterion fails.
"""
import json
import os
import sys
import time

import mpmath as mp
import numpy as np

from factored_check import factored_z, kernel_report
from octo_corrector import delta_digits, load_o, o8, save_o
import form_s

FS_MUT_FLUX = 51  # form_s.rs

DEF = dict(kc=None, ks=None, a="1", budget=None, out=None, tag=None, node="-1", kfreeze=None, freeze_m="0", two_pi="1",
           dDelta="1e-10", tol="1e-62", it="12", halvings="6", threads="2", mutate="")


def mpdelta(z):
    with mp.workprec(64 * 53):
        return mp.fsum(mp.mpf(float(np.asarray(p)[-1])) for p in z)


def maxabs(F):
    return float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max())


def main():
    from multidouble import od_axpy
    pos, o = parse(sys.argv[1:])
    for k in ("kc", "ks", "budget", "out"):
        if o[k] is None:
            raise SystemExit(f"--{k} is required")
    kern = kernel_report()
    print("kernel", kern, flush=True)
    z8, meta = load_o(pos[0])
    M, node = int(meta["M"]), int(o["node"])
    if meta.get("held"):
        raise SystemExit(f"held harmonics {meta['held']}: their offset (form_s.HeldS) is not in this script")
    kc, ks, a = int(o["kc"]), int(o["ks"]), float(o["a"])
    kf = meta.get("kfreeze") if o["kfreeze"] is None else (None if o["kfreeze"] == "none" else int(o["kfreeze"]))
    freeze_m, two_pi, mut = int(o["freeze_m"]), int(o["two_pi"]), FS_MUT_FLUX if o["mutate"] == "flux" else 0
    if o["mutate"] not in ("", "flux"):
        raise SystemExit("--mutate takes flux")
    budget, tol = float(o["budget"]), float(o["tol"])
    xj = float(meta["nodes"][node])
    tag = o["tag"] or f"D{meta['D_str']}_kc{kc}_ks{ks}_a{a:g}_x{xj:.4f}_fm{freeze_m}" + (f"_{o['mutate']}" if mut else "")
    os.makedirs(o["out"], exist_ok=True)
    base = os.path.join(o["out"], tag)
    ref = mpdelta(z8)
    print(f"state {pos[0]}: D {meta['D_str']} M {M}, Delta_ref {mp.nstr(ref, 40)}; join at node {node}, x {xj!r}; "
          f"kc {kc} ks {ks} a {a:g}; kfreeze {kf}, freeze_m {freeze_m}, two_pi {two_pi}; mutate '{o['mutate']}'; "
          f"budget {budget:.4g}", flush=True)
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    s = form_s.make_solver_s(D, M, [xj], kt=int(meta.get("kt", 36)), kc=kc, ks=ks, threads=int(o["threads"]),
                             kfreeze=kf, segs=None, mob=a)
    s.set_two_pi(two_pi)
    s.set_freeze_m(freeze_m)
    z = o8(factored_z(z8, meta, node))
    L = len(z[0])
    assert L == 6 * M + 1 and s.size_s == L, (L, s.size_s)
    z = list(z)
    z[0] = z[0].copy()
    z[0][-1] += float(o["dDelta"])
    z = o8(z)

    def resid(zz):
        return s.residual_s([np.ascontiguousarray(p) for p in zz], mut)
    t0 = time.time()
    F = resid(z)
    t_res = time.time() - t0
    nF = maxabs(F)
    print(f"start: Delta {delta_digits(z, 40)}, max |F| {nF:.3e}; one residual {t_res:.3f} s", flush=True)
    recs, conv, floor, gain = [], nF <= tol, False, float("nan")
    log = open(base + ".jsonl", "w")
    for it in range(int(o["it"])):
        if conv or floor:
            break
        t0 = time.time()
        d, _, pmin, pmax = s.newton_s(list(z), mut)
        t_step = time.time() - t0
        lam, acc, trials = 1.0, False, []
        for _ in range(int(o["halvings"]) + 1):
            zt = o8(od_axpy(lam, *[np.ascontiguousarray(p) for p in d], *z))
            try:
                Ft = resid(zt)
                nt = maxabs(Ft)
            except BaseException as e:  # hp panics on a NaN pivot
                if isinstance(e, KeyboardInterrupt):
                    raise
                Ft, nt = None, float("inf")
            trials.append(dict(lam=lam, F=nt))
            if np.isfinite(nt) and nt < nF:
                acc = True
                break
            lam *= 0.5
        eD = np.zeros(L)
        eD[-1] = 1.0
        g = np.asarray(s.olu_solve([eD] + [np.zeros(L)] * 7, True)[0])
        gain = float(np.abs(g).sum())
        rec = dict(it=it, F=nF, dz=float(np.abs(np.asarray(d[0])).max()), dDelta=float(np.asarray(d[0])[-1]),
                   pmin=pmin, pmax=pmax, gain=gain, step_s=round(t_step, 2), trials=trials, accepted=acc,
                   utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
        if acc:
            cut = nF / nt if nt > 0 else float("inf")
            z, F, nF = zt, Ft, nt
            conv = nF <= tol
            floor = not conv and cut < 10.0
            rec.update(F_new=nF, cut=cut, bound=gain * nF, Delta=delta_digits(z, 40), floor=floor)
        log.write(json.dumps(rec) + "\n")
        log.flush()
        recs.append(rec)
        print(f"  it {it}: |F| {rec['F']:.3e} -> {rec.get('F_new', float('nan')):.3e} (lam {lam:g}), |dz| "
              f"{rec['dz']:.2e}, gain {gain:.3e}, bound {rec.get('bound', float('nan')):.3e}, step {t_step:.1f} s, Delta "
              f"{rec.get('Delta', '-')}{'  FLOOR' if floor else ''}", flush=True)
        if not acc:
            print("  no trial lowered max |F|: stopped", flush=True)
            break
    log.close()
    Dl = mpdelta(z)
    diff = Dl - ref
    bound = gain * nF
    ok = (conv or floor) and bound <= budget / 100 and abs(diff) <= budget
    summ = dict(state=pos[0], D=meta["D_str"], M=M, node=node, x_join=xj, kc=kc, ks=ks, a=a, kfreeze=kf,
                freeze_m=freeze_m, two_pi=two_pi, mutate=o["mutate"], dDelta_start=float(o["dDelta"]),
                Delta_ref=mp.nstr(ref, 40), Delta=mp.nstr(Dl, 40), diff=float(diff), budget=budget, F=nF, gain=gain,
                bound=bound, converged=bool(conv), floor=bool(floor), steps=len(recs), residual_s=round(t_res, 3),
                step_s=[r["step_s"] for r in recs], kernel=kern, verdict="PASS" if ok else "FAIL",
                utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
    json.dump(summ, open(base + ".json", "w"), indent=1)
    mt = dict(meta, nodes=[xj], segs=None, kc=kc, ks=ks, hmob=a, kfreeze=kf, freeze_m=freeze_m, two_pi=two_pi,
              factored=True, source=os.path.basename(pos[0]))
    save_o(base + ".npz", z, mt)
    print(f"Delta {mp.nstr(Dl, 40)} - Delta_ref = {mp.nstr(diff, 4)} (budget {budget:.4g}); max |F| {nF:.3e}, gain "
          f"{gain:.3e}, bound {bound:.3e}; {'converged' if conv else 'floor' if floor else 'not converged'}: "
          f"{summ['verdict']}", flush=True)
    sys.exit(0 if ok else 1)


def parse(argv):
    o, pos, i = dict(DEF), [], 0
    while i < len(argv):
        a = argv[i]
        if a.startswith("--"):
            k, eq, v = a[2:].partition("=")
            if not eq:
                i += 1
                v = argv[i]
            if k not in o:
                raise SystemExit(f"unknown option --{k}")
            o[k] = v
        else:
            pos.append(a)
        i += 1
    return pos, o


if __name__ == "__main__":
    main()
