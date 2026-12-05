# Copy of wip/i1162 ddb3f858 hp/i1162/common.py (blob fc48eaa0), unchanged below this line.
"""Shared by #1162's scripts: the released form-S states, their blocks, and their scaled values at 160 digits.

States come from a raw-data checkout (--raw ROOT, a worktree of choptuik-large-d-raw, never pulled): the ladder records
I1098-mac-a/ladder_records/D*/release_ls_h<K>_D<D>.0000.npz and the far points' tails I1162-mac/states/D*_tail/
release_ls_h<K>_D<D>.0000.npz (copies of dh610's D 32000 and mm5's D 50000 tails). A state named h<K> has p1's
harmonics up to K released; the loading and coefficient code is harmonics_vs_D.py's.
"""
import glob
import json
import os
import re
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)
import harmonics_vs_D as hv  # noqa: E402  (sets mp.mp.dps = 160)

mp.mp.dps = 160

ODD = ("p1", "mh")  # plus every node's p and m: odd fields (odd harmonics); c0 and c: even fields


def groups(M, K):
    """form_s.groups_s's layout, in order: p1, c0, node i's p, m, c, then m_h (Delta, the last entry, in none)"""
    g = {"p1": (0, M), "c0": (M, 2 * M)}
    for i in range(K):
        b = 2 * M + 3 * M * i
        for f, nm in enumerate("pmc"):
            g[f"n{i}{nm}"] = (b + f * M, b + (f + 1) * M)
    o = 2 * M + 3 * M * K
    g["mh"] = (o, o + M)
    return g


def is_odd(name):
    return name in ODD or name[-1] in "pm"


def states(raw, ladder_only=False):
    """every released state under raw as dicts (D_str, n, h, path, tail), sorted by n then h"""
    out = []
    pats = [os.path.join(raw, "I1098-mac-a", "ladder_records", "D*", "release_ls_h*_D*.0000.npz")]
    if not ladder_only:
        pats.append(os.path.join(raw, "I1162-mac", "states", "D*_tail", "release_ls_h*_D*.0000.npz"))
    for pat in pats:
        for p in glob.glob(pat):
            m = re.search(r"release_ls_h(\d+)_D([0-9.]+)\.npz$", p.replace(".0000.npz", ".npz"))
            out.append(dict(D_str=m.group(2) + ".0", h=int(m.group(1)), path=p, tail="_tail" in p))
    for s in out:
        s["n"] = mp.mpf(s["D_str"]) - 2
    out.sort(key=lambda s: (s["n"], s["h"]))
    return out


def read(s):
    """parts, meta of a state, and its eight-part sum z as mp numbers (the vector, Delta last)"""
    parts, meta = hv.load(s["path"])
    z = [mp.fsum([mp.mpf(float(p[i])) for p in parts]) for i in range(len(parts[0]))]
    return parts, meta, z


def scale(z, n, M, K):
    """form_s.scale_s at 160 digits: p1, p, m, m_h times sqrt(n); c0, c as (v - 1) n; Delta as is"""
    y = list(z)
    sq = mp.sqrt(n)
    for nm, (a, b) in groups(M, K).items():
        for i in range(a, b):
            y[i] = z[i] * sq if is_odd(nm) else (z[i] - 1) * n
    return y


def unscale(y, n, M, K):
    z = list(y)
    sq = mp.sqrt(n)
    for nm, (a, b) in groups(M, K).items():
        for i in range(a, b):
            z[i] = y[i] / sq if is_odd(nm) else 1 + y[i] / n
    return z


def read_all(raw, ladder_only=False):
    """states with their meta and scaled vectors: dicts with the keys of states() plus meta, M, K, z, y"""
    out = []
    for s in states(raw, ladder_only):
        parts, meta, z = read(s)
        M, K = int(meta["M"]), len(meta["nodes"])
        s["n"] = mp.mpf(meta["D_str"]) - 2
        s.update(meta=meta, M=M, K=K, z=z, y=scale(z, s["n"], M, K), parts=parts)
        out.append(s)
    return out
