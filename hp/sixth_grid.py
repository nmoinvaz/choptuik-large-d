#!/usr/bin/env python3
"""A solved state of the sixth echoing solution (#1326) solved again on more points in tau, by Newton with one Jacobian kept.

    python3 sixth_grid.py STATE.npz OUT.npz --M 48 [--kf 5 --threads 2 --ks N --it 30 --mutate none|ties] [--allow_unraw]

The state is resampled to --M points (Moebius parameter of the horizon series 0, sixth_walk.py's prep) and its harmonics above
--kf are tied by its own ratios. A 32-point solution is within 5e-5 in Delta of the 48-point one at D 74 and closer above, so
Newton starts inside its radius. The quad-double residual is taken at every step and the Jacobian (with its quad-double columns,
minutes at M 48) once, again only where a step is not 3 times shorter than the one before while above 1e-9. After the first
converged point the ties are taken from the solution and, where they differ by more than 1e-9, it is solved again with the same
factors. It ends at a step of 1e-13 or less in the weighted unknowns, or one of 1e-11 or less that no longer halves; one
direction of the highest harmonics sees two almost equal roots and converges linearly there, with Delta at rest. OUT.npz and
OUT.npz.jsonl are ladder_solve.py's state and record, so that fourth_solution_low.py reads them. --mutate=ties multiplies the
first tie by 1.1: the run then converges to another Delta, which the comparison with the unmutated run shows.
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from form_s import resample_s, scale_s  # noqa: E402
from ladder_reduce import C, move  # noqa: E402
from ladder_solve import setup  # noqa: E402
from ladder_8up_full import delta  # noqa: E402
from ladder_8up_same import own_tail  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402

TOP = 23


def newton(c, z, lu, w, say, it_max):
    """(z, |F|, step, the factors) after Newton with the factors lu, taken again where the steps stall above 1e-9; None where
    it fails"""
    from multidouble import DDLu
    last = None
    f = c.F(z)
    for it in range(it_max):
        t0 = time.time()
        nF = float(np.abs(np.asarray(f[0])).max())
        if lu is None:
            J = c.J(z)
            lu = DDLu(C(J[0]), C(J[1]))
        d = lu.solve(C(-np.asarray(f[0])), C(-np.asarray(f[1])))
        dh, dl = np.asarray(d[0]), np.asarray(d[1])
        big = float(np.abs(w * dh).max())
        print(f"    {say} it {it}: |F| {nF:.2e}, step {big:.1e}, Delta {mp.nstr(delta(z) + mp.mpf(float(dh[-1])), 18)}, "
              f"{time.time() - t0:.0f} s", flush=True)
        if not np.isfinite(big) or big > 1e-2:
            return None
        if big <= 1e-13 or (last is not None and big <= 1e-11 and big > last / 2):
            z = move(z, dh, dl)
            f = c.F(z)
            return z, float(np.abs(np.asarray(f[0])).max()), big, lu
        if last is not None and big > last / 3 and big > 1e-9:
            lu, last = None, None
            continue
        z, last = move(z, dh, dl), big
        f = c.F(z)
    return None


def ties(z, M, kf):
    return {n: v for n, v in own_tail([C(np.asarray(p)) for p in z], M, kf, TOP)[1].items() if n > kf}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("out")
    for name, value in (("M", 48), ("kf", 5), ("threads", 2), ("ks", 0), ("it", 30)):
        ap.add_argument(f"--{name}", type=int, default=value)
    ap.add_argument("--mutate", default="none", choices=["none", "ties"])
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    mp.mp.dps = 70
    require_raw(a.out, allow=a.allow_unraw)
    t0 = time.time()
    z8, meta = load_o(a.state)
    M0, M, K = int(meta["M"]), a.M, len(meta["nodes"])
    if M0 != M:
        z8, meta = resample_s(z8, M0, M, K), dict(meta, M=M, hmob=0.0)
    z = [C(np.asarray(p)) for p in z8[:4]]
    start = delta(z)
    D, ks = meta["D_str"], a.ks or int(meta["ks"])
    held = ties(z, M, a.kf)
    if a.mutate == "ties":
        held[min(held)] *= mp.mpf("1.1")
    c = setup(meta, D, a.kf, ks, a.threads, z[0])
    c.tie_tail(held)
    o = np.zeros(c.L)
    w = scale_s(o + 1.0, c.D, M, K) - scale_s(o, c.D, M, K)
    print(f"D {D}, M {M0} -> {M}, kf {a.kf}, ks {ks}, from {os.path.basename(a.state)}: Delta {mp.nstr(start, 20)}", flush=True)
    lu, apart = None, None
    for turn in range(3):
        got = newton(c, z, lu, w, f"ties {turn}", a.it)
        if got is None:
            print(f"NOT SOLVED D {D}: Newton fails, {time.time() - t0:.0f} s", flush=True)
            return 1
        z, nF, step, lu = got
        now = ties(z, M, a.kf)
        apart = max(float(abs(now[n] - held[n])) for n in held)
        print(f"  Delta {mp.nstr(delta(z), 34)}, |F| {nF:.1e}, ties {apart:.1e} from the solution's own", flush=True)
        if apart <= 1e-9 or a.mutate == "ties":
            break
        held = now
        c.tie_tail(held)
    e = np.zeros(c.L)
    e[-1] = 1.0
    gain = float(np.abs(np.asarray(lu.solve(C(e), C(0 * e), transpose=True)[0])).sum())
    amp = c.amp(z)
    rec = dict(D=D, M=M, kf=a.kf, ks=ks, Delta=mp.nstr(delta(z), 40), A=abs(amp[1]), h={k: abs(v) for k, v in amp.items()}, F=nF,
               gain=gain, utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), step=step, ties_apart=apart,
               start=os.path.basename(a.state), from_Delta=mp.nstr(start, 40), method="sixth_grid", mutate=a.mutate,
               seconds=round(time.time() - t0))
    m = {k: meta[k] for k in ("M", "nodes", "kt", "kc", "form", "hmob") if k in meta}
    m.update(D=float(c.D), D_str=D, ks=ks, kfreeze=a.kf, segs=c.segs, F=nF, solved=True, plan_tol=1e-38, parts=4, source="sixth_grid.py")
    save_o(a.out, list(z) + [np.zeros(c.L)] * 4, m)
    with open(a.out + ".jsonl", "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    print(f"SOLVED D {D}, M {M}, kf {a.kf}: Delta {rec['Delta']}, change from {M0} points {mp.nstr(delta(z) - start, 5)}, "
          f"|F| {nF:.1e}, {rec['seconds']} s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
