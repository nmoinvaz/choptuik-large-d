"""#1129: one octo-double residual's time on a state, in the state's own layout and in the factored one.

The state's layout is its nodes, Taylor segments, kc, ks and Moebius a; the factored one is one node at the join (the
last node), the centre series to --kc and A_0 to --ks with Moebius --a (factored_check.make_fact). Each time is the
least of --reps calls of residual_s, wall clock, at --threads. The script also reports how far each factored truncation
is from its limit at the state: the change in the centre rows from kc to kc + 40 and in the horizon rows from ks to
ks + 40 (a size, not an error bar).

    python3 factored_cost.py STATE.npz --kc 120 --ks 160 [--a 1] [--reps 3] [--threads 2] [--today 1] [--out F.jsonl]

--today 0 skips the state's own layout (its residual takes minutes past D 1e5).
"""
import json
import sys
import time

import mpmath as mp
import numpy as np

from factored_check import factored_z, kernel_report, make_fact
from octo_corrector import load_o, o8
import form_s

DEF = dict(kc=None, ks=None, a="1", reps="3", threads="2", today="1", out="")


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


def timed(s, z, reps):
    best, F = float("inf"), None
    for _ in range(reps):
        t0 = time.time()
        F = s.residual_s([np.ascontiguousarray(p) for p in z])
        best = min(best, time.time() - t0)
    return best, F


def total(F):
    return np.asarray(F[0]) + np.asarray(F[1])


def exact(F, rows):
    """each row's value as the exact sum of its eight parts"""
    with mp.workprec(64 * 53):
        return [mp.fsum(mp.mpf(float(p[i])) for p in F) for i in rows]


def dmax(Fa, Fb, rows):
    with mp.workprec(64 * 53):
        return float(max(abs(x - y) for x, y in zip(exact(Fa, rows), exact(Fb, rows))))


def main():
    pos, o = parse(sys.argv[1:])
    kern = kernel_report()
    print("kernel", kern, flush=True)
    z8, meta = load_o(pos[0])
    M, kc, ks, a, reps, th = int(meta["M"]), int(o["kc"]), int(o["ks"]), float(o["a"]), int(o["reps"]), int(o["threads"])
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    rec = dict(state=pos[0], D=meta["D_str"], M=M, threads=th, reps=reps, kernel=kern)
    if o["today"] == "1":
        t0 = time.time()
        s = form_s.make_solver_s(D, M, meta["nodes"], kt=int(meta.get("kt", 36)), kc=int(meta["kc"]),
                                 ks=int(meta["ks"]), threads=th, kfreeze=meta.get("kfreeze"), segs=meta.get("segs"),
                                 mob=float(meta.get("hmob") or 0.0))
        t_make = time.time() - t0
        t_res, F = timed(s, o8(z8), reps)
        rec["today"] = dict(K=len(meta["nodes"]), kc=int(meta["kc"]), ks=int(meta["ks"]), a=meta.get("hmob"),
                            steps=sum(len(g) - 1 for g in meta["segs"]) if meta.get("segs") else None,
                            L=len(z8[0]), make_s=round(t_make, 3), residual_s=round(t_res, 4),
                            F=float(np.abs(total(F)).max()))
        print(f"D {meta['D_str']} M {M}, the state's layout: K {len(meta['nodes'])}, kc {meta['kc']}, ks {meta['ks']}, "
              f"a {meta.get('hmob')}, {rec['today']['steps']} Taylor steps, L {len(z8[0])}: one residual "
              f"{t_res:.4f} s, max |F| {rec['today']['F']:.3e}", flush=True)
    zf = o8(factored_z(z8, meta))
    out = {}
    for kc_, ks_ in ((kc, ks), (kc + 40, ks), (kc, ks + 40)):
        s = make_fact(meta, kc_, ks_, a, th, kfreeze=None)
        t_res, F = timed(s, zf, reps)
        out[(kc_, ks_)] = (t_res, [np.asarray(p) for p in F])
    t_res, F = out[(kc, ks)]
    rc, rh = range(3 * M), range(3 * M, 6 * M)
    d_c = dmax(F, out[(kc + 40, ks)][1], rc)
    d_h = dmax(F, out[(kc, ks + 40)][1], rh)
    rec["factored"] = dict(kc=kc, ks=ks, a=a, L=6 * M + 1, residual_s=round(t_res, 4),
                           F_centre=float(np.abs(total(F)[:3 * M]).max()), F_horizon=float(np.abs(total(F)[3 * M:6 * M]).max()),
                           d_centre_kc40=d_c, d_horizon_ks40=d_h,
                           residual_s_kc40=round(out[(kc + 40, ks)][0], 4), residual_s_ks40=round(out[(kc, ks + 40)][0], 4))
    print(f"factored: kc {kc}, ks {ks}, a {a:g}, L {6 * M + 1}: one residual {t_res:.4f} s (kc + 40: "
          f"{out[(kc + 40, ks)][0]:.4f} s, ks + 40: {out[(kc, ks + 40)][0]:.4f} s); max |F| centre "
          f"{rec['factored']['F_centre']:.3e}, horizon {rec['factored']['F_horizon']:.3e}; change kc -> kc + 40 "
          f"{d_c:.3e}, ks -> ks + 40 {d_h:.3e}", flush=True)
    rec["utc"] = time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())
    if o["out"]:
        with open(o["out"], "a") as f:
            f.write(json.dumps(rec) + "\n")


if __name__ == "__main__":
    main()
