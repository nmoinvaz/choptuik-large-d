#!/usr/bin/env python3
"""#1162 step 1: do the released form-S states share one block layout across D, and which blocks move?

    python3 -I layout.py --raw ../../../choptuik-large-d-raw-i1162 [--out layout] [--mutate=node]

Reads every released state (common.states), compares their meta and vector layout, and writes <out>.csv (one row per
state), <out>_nodes.csv (each node's x against D, with its fit in 1/n) and <out>_trunc.csv (D 50000's h13, h15 and h17
states, block by block: what a truncation step does to each block). Checks 1-4 are those posted on #1162 before the run.
Exit 0 if checks 1 and 3 hold for every block except moved ones, 1 if the layout is not common. --M=48 keeps only the
states of that M (the others are listed and left out). --family=DMIN: a moved node's x is fitted in 1/n over the states
with D at least DMIN only (the x of the largest D, where it is a smooth function of D). --mutate=node changes one
state's node 2 by 1e-6 and exits 0 only if the control fires (node 2's blocks class as moves), 1 otherwise.
"""
import csv
import json
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as cm  # noqa: E402

ORDER = ["p1", "c0"]


def opt(name, default=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{name}="):
            return a.split("=", 1)[1]
    return default


def fit_in_u(us, xs, deg):
    """least-squares polynomial of degree deg in u (scaled by max u), as a list of coefficients of (u/sc)^j, and sc"""
    sc = max(us)
    A = mp.matrix([[(u / sc) ** j for j in range(deg + 1)] for u in us])
    c = mp.lu_solve(A.T * A, A.T * mp.matrix(xs))
    return [c[j] for j in range(deg + 1)], sc


def main():
    mp.mp.dps = cm.DPS
    raw = opt("raw")
    out = opt("out", "layout")
    mutate = opt("mutate", "none")
    if raw is None:
        raise SystemExit(__doc__)
    S = cm.read_all(raw)
    Mkeep = opt("M")
    if Mkeep:
        left_out = [s for s in S if s["M"] != int(Mkeep)]
        S = [s for s in S if s["M"] == int(Mkeep)]
        print(f"--M={Mkeep}: left out {len(left_out)} states: "
              + ", ".join(f"D {s['D_str']} (M {s['M']})" for s in left_out))
    moved0 = {i for i in range(S[0]["K"]) if len({x["meta"]["nodes"][i] for x in S}) > 1}
    if mutate == "node":
        tgt = next(s for s in S if s["D_str"] == "10000.0")
        nodes = list(tgt["meta"]["nodes"])
        nodes[2] += 1e-6
        tgt["meta"] = dict(tgt["meta"], nodes=nodes)
        print(f"MUTATE: D 10000's node 2 moved by 1e-6 (control: must class node 2's blocks as moves)")
    bad = []

    # check 1: one vector layout
    print(f"{len(S)} released states, D {S[0]['D_str']} to {S[-1]['D_str']}\n\ncheck 1: one vector")
    key = lambda s: (s["meta"].get("form"), s["meta"].get("parts"), s["M"], s["K"], len(s["z"]), len(s["parts"]))  # noqa: E731
    keys = {key(s) for s in S}
    print(f"  (form, parts, M, K, length, part arrays) over all states: {sorted(keys, key=str)}")
    for s in S:
        M, K = s["M"], s["K"]
        if len(s["z"]) != 3 * M * (K + 1) + 1:
            bad.append(f"D {s['D_str']} h{s['h']}: length {len(s['z'])} is not 3M(K+1)+1 = {3 * M * (K + 1) + 1}")
    if len(keys) != 1:
        bad.append(f"states differ in (form, parts, M, K, length, part arrays): {sorted(keys, key=str)}")
    g0 = cm.groups(S[0]["M"], S[0]["K"])
    print(f"  groups (form_s order): {', '.join(g0)}, Delta (the last entry)")

    # one row per state
    with open(f"{out}.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["D", "n", "released_h", "M", "K", "length", "form", "kt", "kc", "ks", "kfreeze", "hmob"]
                   + [f"node{i}" for i in range(S[0]["K"])] + ["segs_per_node", "segs_total", "tail_copy", "state"])
        for s in S:
            m = s["meta"]
            sg = [len(g) for g in m["segs"]]
            w.writerow([m["D_str"], mp.nstr(s["n"], 12), s["h"], s["M"], s["K"], len(s["z"]), m.get("form"), m.get("kt"),
                        m.get("kc"), m.get("ks"), m.get("kfreeze"), m.get("hmob")] + [repr(x) for x in m["nodes"]]
                       + [" ".join(map(str, sg)), sum(sg), int(s["tail"]), os.path.basename(s["path"])])

    # check 2: meta fields
    print("\ncheck 2: meta fields, constant or varying")
    skip = {"D", "D_str", "nodes", "segs"}
    fields = sorted({k for s in S for k in s["meta"]} - skip)
    kind = {}
    for f in fields:
        vals = [s["meta"].get(f, "<absent>") for s in S]
        try:
            u = sorted(set(vals), key=str)
        except TypeError:
            u = vals
        if len(u) == 1:
            print(f"  {f:14s} constant: {str(u[0])[:60]}")
            continue
        nums = [v for v in vals if isinstance(v, (int, float)) and not isinstance(v, bool)]
        if len(nums) == len(vals):
            print(f"  {f:14s} varies: {min(nums)} .. {max(nums)} ({len(u)} values)")
        else:
            print(f"  {f:14s} varies: {', '.join(str(v)[:30] for v in u[:6])}{' ...' if len(u) > 6 else ''}")
        kind[f] = "varies"
    print("  segs: each state's plan of Taylor steps per segment; counts in the CSV")
    print("  fields that change an unknown's meaning: nodes (the x of a block). Discretization only: segs, kt, kc, ks, hmob, "
          "kfreeze")

    # check 3: nodes
    print("\ncheck 3: node x against D")
    moved = []
    K = S[0]["K"]
    with open(f"{out}_nodes.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["node", "D", "n", "x", "moves"])
        for i in range(K):
            xs = [s["meta"]["nodes"][i] for s in S]
            mv = len(set(xs)) > 1
            if mv:
                moved.append(i)
            print(f"  node {i}: x {min(xs)!r} .. {max(xs)!r}  {'MOVES' if mv else 'fixed'}")
            for s, x in zip(S, xs):
                w.writerow([i, s["meta"]["D_str"], mp.nstr(s["n"], 12), repr(x), int(mv)])
    dmin = mp.mpf(opt("family", "0"))
    for i in moved:
        v = {}
        for s in S:  # one state per D for the fit
            v[s["D_str"]] = s
        allp = sorted(v.values(), key=lambda s: s["n"])
        print(f"  node {i}: x by D (n (1/sqrt(2) - x) shows how smooth it is):")
        prev = None
        for s in allp:
            x = mp.mpf(s["meta"]["nodes"][i])
            note = "" if prev is None or x == prev else "  <- changes"
            print(f"    D {s['D_str']:>8s}  x {mp.nstr(x, 16)}  n (1/sqrt(2) - x) {mp.nstr(s['n'] * (1 / mp.sqrt(2) - x), 8)}{note}")
            prev = x
        pts = [s for s in allp if mp.mpf(s["D_str"]) >= dmin]
        us = [1 / s["n"] for s in pts]
        xs = [mp.mpf(s["meta"]["nodes"][i]) for s in pts]
        for deg in (1, 2, 3):
            if deg >= len(pts):
                continue
            c, sc = fit_in_u(us, xs, deg)
            res = max(abs(sum(c[j] * (u / sc) ** j for j in range(deg + 1)) - x) for u, x in zip(us, xs))
            print(f"  node {i}: x(1/n) polynomial of degree {deg} through the {len(pts)} D from {mp.nstr(dmin, 6)} up: "
                  f"x(inf) {mp.nstr(c[0], 12)}, largest residual {mp.nstr(res, 3)}")
    print(f"  1/sqrt(2) = {mp.nstr(1 / mp.sqrt(2), 12)} (for comparison with node x(inf))")

    # blocks: same quantity at every D?
    print("\n  block class")
    cls = {}
    names = list(g0)
    for nm in names:
        node = int(nm[1]) if nm[0] == "n" else None
        c = "moves" if node in moved else "same"
        scl = "sqrt(n) * value" if cm.is_odd(nm) else "(value - 1) * n"
        cls[nm] = c
        print(f"    {nm:4s} {c:6s} {scl}")
    if mutate == "node":
        fired = 2 not in moved0 and set(moved) == moved0 | {2}
        print(f"\ncontrol {'FIRED' if fired else 'DID NOT FIRE'}: node 2 fixed before (moved nodes {sorted(moved0)}), "
              f"moved nodes after: {sorted(moved)}")
        sys.exit(0 if fired else 1)
    if len(moved) == K:
        bad.append("every node block moves")

    # check 4: truncation, D 50000's h13, h15, h17
    print("\ncheck 4: truncation, D 50000's h13, h15, h17 (scaled units; Delta last)")
    by_h = {s["h"]: s for s in S if s["D_str"] == "50000.0"}
    if sorted(by_h) != [13, 15, 17]:
        print(f"  D 50000 has states h{sorted(by_h)}, not h13, h15, h17: check 4 skipped")
        bad.append("D 50000 lacks h13, h15 and h17")
    else:
        rows = []
        print(f"  {'block':5s} {'max|y|':>10s} {'h13->h15':>10s} {'h15->h17':>10s} {'ratio':>7s} {'geometric tail past h17':>24s}")
        names2 = names + ["Delta"]
        for nm in names2:
            a, b = g0[nm] if nm != "Delta" else (len(by_h[17]["z"]) - 1, len(by_h[17]["z"]))
            ys = {h: by_h[h]["y"][a:b] for h in by_h}
            top = max(abs(v) for v in ys[17])
            d1 = max(abs(x - y) for x, y in zip(ys[15], ys[13]))
            d2 = max(abs(x - y) for x, y in zip(ys[17], ys[15]))
            r = d2 / d1 if d1 else mp.mpf(0)
            tail = d2 * r / (1 - r) if r < 1 else mp.inf
            rows.append([nm, mp.nstr(top, 12), mp.nstr(d1, 6), mp.nstr(d2, 6), mp.nstr(r, 4), mp.nstr(tail, 4),
                         mp.nstr(d1 / top, 4), mp.nstr(d2 / top, 4)])
            print(f"  {nm:5s} {mp.nstr(top, 4):>10s} {mp.nstr(d1, 3):>10s} {mp.nstr(d2, 3):>10s} {mp.nstr(r, 3):>7s} "
                  f"{mp.nstr(tail, 3):>24s}")
        with open(f"{out}_trunc.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["block", "max_abs_y_h17", "max_abs_dy_h13_h15", "max_abs_dy_h15_h17", "ratio",
                        "geometric_tail_past_h17", "rel_h13_h15", "rel_h15_h17"])
            w.writerows(rows)
        # the kfreeze of the other states: p1 harmonics above it are zero in them
        kf = sorted({(s["meta"].get("kfreeze"), s["h"]) for s in S})
        print(f"  (kfreeze, released h) over all states: {kf}")

    print("\nverdict:")
    if bad:
        print("  STOP, no common layout:")
        for b in bad:
            print(f"    {b}")
        sys.exit(1)
    mv = ", ".join(f"node {i}" for i in moved) or "none"
    print(f"  common layout: check 1 holds for all {len(S)} states; blocks that move with D: {mv}")


if __name__ == "__main__":
    main()
