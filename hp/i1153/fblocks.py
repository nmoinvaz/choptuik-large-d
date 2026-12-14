#!/usr/bin/env python3
"""#1153: where a tilted state's residual sits, and with --step where its Newton step goes. Per residual block (one per
matching condition, driver.block_norms' split) and field: the largest |F| and how much of the block's spectrum lies in
the top band of harmonics (k/M above 0.8). With --step, the same per unknowns' block (the centre, each node, the
horizon) for the f64 Newton step dz = -J^-1 F, from one Jacobian; nothing is saved.

    python3 hp/i1153/fblocks.py STATE.npz [--D D --Delta0 S] [--step] [--threads 10] [--mutate=plant:B]
    python3 hp/i1153/fblocks.py STATE.npz [--D D --Delta0 S] --diff LATER.npz [--mutate=plant:B]

STATE is a tilted state written by pilot.py (converged or _fail). --D and --Delta0 make the copy start as pilot.py does
(start_state). The top-band share of a field is max |c_k| over k/M > 0.8 divided by max |c_k| over all k, from the
transform of the field on the doubled grid [f, -f] (odd and even harmonics alike). Prints only.

--mutate=plant:B, the planted check: node B's unknowns get a relative change of 1e-9 before the residual. Pass: a
residual block that touches node B (its own condition or the one before it) holds the largest |F|, at least 100 times
the unplanted state's largest. Run it on a converged state; it exits 1 otherwise. Its control, --mutate=noplant:B,
changes nothing and must exit 1.

--diff LATER.npz reports, per unknowns' block, how far a later state of the same M and nodes (a pilot checkpoint or its
result) lies from STATE's start: the steps a run took, without a Jacobian or a solver. With --mutate=plant:B and LATER the
same file as STATE (no --D), node B's unknowns of LATER get a relative change of 1e-9. Pass: node B's block holds the
largest difference, above 0 and at least 100 times every other block's. Its control, --mutate=noplant:B, must exit 1.
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

from hpkernel.driver import block_norms, load, newton_step  # noqa: E402
from pilot import Chart, start_state  # noqa: E402

TOP = 0.8
NAMES = ("f0", "f1", "f2", "f3")


def top_share(f):
    """max |c_k| over k/M > TOP against max |c_k|, on the doubled grid"""
    M = len(f)
    c = np.abs(np.fft.rfft(np.r_[f, -f]))
    k = np.arange(len(c))
    big = c.max()
    return float(c[k > TOP * M].max() / big) if big > 0 else 0.0


def report_blocks(title, v, M, labels):
    """per 4M block of v: the largest |v|, its field, and each field's top-band share"""
    print(title)
    print("  block  where                  max|v|      field  top share per field (f0 f1 f2 f3)")
    nb = (len(v) - 1) // (4 * M)
    rows = []
    for b in range(nb):
        blk = v[b * 4 * M:(b + 1) * 4 * M].reshape(4, M)
        mx = np.abs(blk).max(axis=1)
        f = int(mx.argmax())
        sh = [top_share(blk[i]) for i in range(4)]
        rows.append((b, float(mx.max()), f))
        print(f"  {b:5d}  {labels[b]:22s} {mx.max():10.3e}  {NAMES[f]:5s}  " + " ".join(f"{s:6.3f}" for s in sh))
    print(f"  last entry (the Delta row): {abs(float(v[-1])):.3e}")
    return rows


def report_unknowns(title, dz, M, nodes):
    """per unknowns' block of dz (the centre, each node, the horizon): the largest |dz|, its field, top-band shares"""
    K = len(nodes)
    print(f"{title}: max|dz| {np.abs(dz).max():.3e}, dDelta {dz[-1]:+.3e}")
    print("  unknowns  max|dz|     field  top share per field")
    parts = [("centre", dz[:2 * M].reshape(2, M))]
    parts += [(f"node {i} x {nodes[i]:.4g}", dz[2 * M + 4 * M * i:2 * M + 4 * M * (i + 1)].reshape(4, M))
              for i in range(K)]
    parts += [("horizon", dz[2 * M + 4 * M * K:-1].reshape(-1, M))]
    rows = []
    for name, blk in parts:
        mx = np.abs(blk).max(axis=1)
        rows.append((name, float(mx.max())))
        print(f"  {name:22s} {mx.max():10.3e}  {NAMES[int(mx.argmax())]:5s}  "
              + " ".join(f"{top_share(r):6.3f}" for r in blk))
    return rows


def diff(a, zh, zl, meta):
    """--diff: the later state's distance from the start, per unknowns' block; with --mutate the planted check"""
    lh, ll, lm = load(a.diff)
    M, nodes = int(meta["M"]), list(meta["nodes"])
    if len(lh) != len(zh) or int(lm["M"]) != M or list(lm["nodes"]) != nodes:
        raise SystemExit("--diff is not a state of the same M and nodes")
    lh = np.array(lh, dtype=float)
    if a.mutate:
        B = int(a.mutate.split(":")[1])
        o = 2 * M + 4 * M * B
        lh[o:o + 4 * M] *= 1 + (0.0 if a.mutate.startswith("noplant:") else 1e-9)
    dz = (lh - np.asarray(zh, dtype=float)) + (np.asarray(ll, dtype=float) - np.asarray(zl, dtype=float))
    print(f"{os.path.basename(a.diff)} (D {lm['D']}) against {os.path.basename(a.state)}'s start (D {meta['D']}, "
          f"Delta {float(zh[-1]) + float(zl[-1]):.16g}); M {M}, {len(nodes)} nodes")
    rows = report_unknowns("later state minus start", dz, M, nodes)
    if not a.mutate:
        return 0
    name = f"node {B} x {nodes[B]:.4g}"
    top = max(rows, key=lambda r: r[1])
    rest = max((v for n, v in rows if n != name), default=0.0)
    ok = top[0] == name and top[1] > 0 and top[1] >= 100 * rest
    print(f"check: largest block {top[0]} ({top[1]:.3e}) against {name} and 100x the rest ({rest:.3e}): "
          f"{'pass' if ok else 'FAILED'}")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("state")
    ap.add_argument("--D", type=float)
    ap.add_argument("--Delta0")
    ap.add_argument("--step", action="store_true")
    ap.add_argument("--diff", help="a later state of the same M and nodes, reported against STATE's start")
    ap.add_argument("--threads", type=int, default=10)
    ap.add_argument("--A", type=float, default=1.45e-3)
    ap.add_argument("--kappa", type=float, default=5.5)
    ap.add_argument("--mutate", default="")
    a = ap.parse_args()
    if a.mutate and not a.mutate.startswith(("plant:", "noplant:")):
        ap.error("--mutate takes plant:B or noplant:B")
    zh, zl, meta, segs_t, iv = start_state(*load(a.state), a.D, a.Delta0)
    if a.diff:
        return diff(a, zh, zl, meta)
    M = int(meta["M"])
    ch = Chart(zh, zl, meta, a.threads, a.A, a.kappa, 0, 1e-30, 0.05, segs_t, iv, lambda m: None)
    nodes = ch.nodes
    K = len(nodes)
    # residual block b: b = 0 the condition at the first node, then one per segment's end, then the horizon's
    rlab = [f"node {min(b, K - 1)} x {nodes[min(b, K - 1)]:.4g}" for b in range(K + 1)]
    rlab[-1] = f"horizon (after x {nodes[-1]:.4g})"
    if ch.b is not None:
        rlab[ch.b + 1] += " tilted"

    def residual(h, l):
        fh, fl = ch.s.residual(h, l)
        return np.asarray(fh) + np.asarray(fl), np.asarray(fh), np.asarray(fl)

    F, fh, fl = residual(zh, zl)
    print(f"{os.path.basename(a.state)}: D {meta['D']}, M {M}, {K} nodes, tilted segment {ch.b}; max|F| "
          f"{np.abs(F).max():.3e}, |F|_2 {np.linalg.norm(F):.3e}")
    if len(block_norms(ch.s, fh, fl)) != K + 2:
        raise SystemExit(f"block_norms gives {len(block_norms(ch.s, fh, fl))} blocks, not K + 2 = {K + 2}")
    if a.mutate:
        B = int(a.mutate.split(":")[1])
        o = 2 * M + 4 * M * B
        ph = np.array(zh)
        rel = 0.0 if a.mutate.startswith("noplant:") else 1e-9
        ph[o:o + 4 * M] *= 1 + rel
        P, _, _ = residual(ph, zl)
        rows = report_blocks(f"planted: node {B}'s unknowns times 1 + {rel:g}", P, M, rlab)
        b, mx, _ = max(rows, key=lambda r: r[1])
        ok = b in (B, B + 1) and mx >= 100 * np.abs(F).max()
        print(f"check: largest block {b} ({mx:.3e}) against node {B}'s blocks {B}, {B + 1} and 100x the unplanted "
              f"{np.abs(F).max():.3e}: {'pass' if ok else 'FAILED'}")
        return 0 if ok else 1
    report_blocks("residual F", F, M, rlab)
    if a.step:
        dh, dl, *_ = newton_step(ch.s, zh, zl, jac="f64")
        dz = np.asarray(dh) + np.asarray(dl)
        report_unknowns("Newton step (f64 Jacobian)", dz, M, nodes)
    return 0


if __name__ == "__main__":
    sys.exit(main())
