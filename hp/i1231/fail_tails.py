#!/usr/bin/env python3
"""Where a stalled lift's residual sits: for each state, its residual's largest entry per node block, the centre and
horizon series' tails (lowD_dd.tails) and their ratio per order over the last orders, and a reading of the floor.

    cd hp && python3 i1231/fail_tails.py STATE.npz [STATE.npz ...] [--threads=6] [--ks=N] [--kc=N] [--out=F.jsonl]

Each state's meta must hold its plan (segs) and its series orders. The reading, per state:
  horizon  the largest block is the last one and the horizon tail is at least 0.1 of max |F|
  centre   the largest block is the first one and the centre tail is at least 0.1 of max |F|
  none     max |F| at most 1e-25 (a converged state)
  other    anything else: the floor is not a series tail
--ks / --kc override the state's series orders, the planted control: a converged state read with a much smaller ks
must read "horizon", and with its own ks "none". The ratio is (t[-1] / t[-1-w]) ** (1 / w) of the terms
t_n = max |c_n| (x / sigma)^n, w = min(50, a third of the orders), x the first node (centre) or 1 - the last (horizon).
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # hp/, for lowD_dd
from hpkernel import driver as drv  # noqa: E402
import lowD_dd  # noqa: E402


def ratio(s, zh, zl, which, x, M):
    """the terms' ratio per order over the last w orders, and w"""
    try:
        h, l = s.series(zh, zl, which, True)
        sig = s.series_scale(which)
    except TypeError:
        h, l = s.series(zh, zl, which)
        sig = 1.0
    c = np.abs((np.asarray(h) + np.asarray(l)).reshape(-1, 4, M)).max(axis=(1, 2))
    t = c * (x / sig) ** np.arange(len(c))
    w = min(50, len(t) // 3)
    if w < 1 or not t[-1 - w] > 0:
        return float("nan"), w
    return float((t[-1] / t[-1 - w]) ** (1.0 / w)), w


def read(path, threads, ks=None, kc=None):
    zh, zl, m = drv.load(path)
    if not m.get("segs"):
        return dict(state=path, error="no segs in the meta")
    M, nodes = int(m["M"]), list(m["nodes"])
    kc, ks = int(kc or m["kc"]), int(ks or m["ks"])
    s = drv.make_solver(m["D"], M, nodes=nodes, kt=m["kt"], kc=kc, ks=ks, segs=m["segs"], threads=threads)
    Fh, Fl = s.residual(zh, zl)
    F = np.abs(np.asarray(Fh) + np.asarray(Fl))
    nb = (len(F) - 1) // (4 * M)
    blocks = [float(F[b * 4 * M:(b + 1) * 4 * M].max()) for b in range(nb)]
    fmax = float(F.max())
    tc, th = lowD_dd.tails(s, zh, zl, nodes, M)
    rc, _ = ratio(s, zh, zl, 0, nodes[0], M)
    rh, w = ratio(s, zh, zl, 1, 1 - nodes[-1], M)
    top = int(np.argmax(blocks))
    if fmax <= 1e-25:
        kind = "none"
    elif top == nb - 1 and th >= 0.1 * fmax:
        kind = "horizon"
    elif top == 0 and tc >= 0.1 * fmax:
        kind = "centre"
    else:
        kind = "other"
    return dict(state=path, D=float(m["D"]), M=M, kc=kc, ks=ks, nodes=[nodes[0], nodes[-1], len(nodes)], F=fmax,
                block_max=top, blocks=nb, F_last_block=blocks[-1], F_first_block=blocks[0],
                F_others=max(blocks[1:-1]) if nb > 2 else None, tail_c=tc, tail_h=th, ratio_c=rc, ratio_h=rh,
                ratio_orders=w, reading=kind)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a.lstrip("-").split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if not args:
        sys.exit(__doc__)
    out = opt.get("out")
    rows = []
    for p in args:
        r = read(p, int(opt.get("threads", 6)), opt.get("ks"), opt.get("kc"))
        rows.append(r)
        if out:
            with open(out, "a") as f:
                f.write(json.dumps(r) + "\n")
        if "error" in r:
            print(f"{p}: {r['error']}", flush=True)
            continue
        print(f"D {r['D']:<10g} M {r['M']:<4} kc {r['kc']:<4} ks {r['ks']:<4} |F| {r['F']:.1e}  block {r['block_max']}"
              f"/{r['blocks'] - 1}  tail_c {r['tail_c']:.1e} tail_h {r['tail_h']:.1e}  ratio_c {r['ratio_c']:.3f}"
              f" ratio_h {r['ratio_h']:.3f}  {r['reading']}", flush=True)
    print(f"readings: " + ", ".join(f"{k} {sum(r.get('reading') == k for r in rows)}"
                                    for k in ("horizon", "centre", "none", "other")))


if __name__ == "__main__":
    main()
