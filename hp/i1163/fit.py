# Copy of wip/i1162 ddb3f858 hp/i1162/fit.py (blob 0e3d8d18), unchanged below this line.
"""#1162's fit code, shared by the planted test (step 2) and the held-out test (step 3).

A block's scaled values at a target D from released states of smaller D: a polynomial in u = 1/n (n = D - 2), fitted by
least squares at 160 digits (u scaled by the largest input u) and evaluated at the target's u. The prediction is linear
in the inputs, pred = sum_j w_j v_j, so one set of weights serves every entry of a block.

Blocks: p1 as one block per odd harmonic k (its (a_k, b_k), scaled by sqrt(n) as form_s.scale_s does), fitted on the
states that released k; c0, each node's p, m, c, m_h as their M scaled samples (common.scale); Delta. Node 4's blocks use
only the states with D >= 10000 (step 1: its x jumps with D below that, so those states hold another quantity). x4, node 4's
position, is one more block (the step 3 test only).

Stated spread (a spread over fit choices, not a bound): for the inputs of a block and a degree d with m inputs, the
largest distance of the prediction from the predictions at (d, m - 1), the m - 1 largest inputs, and at (d + 1, m),
each only where its k inputs number at least its degree + 1. None if neither exists.
"""
import mpmath as mp

import common as cm

NODE4_MIN_D = 10000
ISSUE_SET = {"50000.0": ["10000.0", "20000.0", "32000.0"], "32000.0": ["10000.0", "20000.0"]}


def add_harmonics(S, kmax=17):
    """each state's p1 harmonics (a_k, b_k) sqrt(n), k odd up to min(kmax, its released h), in s['ck']"""
    for s in S:
        ks = [k for k in range(1, kmax + 1, 2) if k <= s["h"] and k < s["M"]]
        c = cm.hv.coeffs(s["parts"], s["M"], ks)
        sq = mp.sqrt(s["n"])
        s["ck"] = {k: (a * sq, b * sq) for k, (a, b) in c.items()}


def block_names(M, K, hmax, with_x=False):
    names = [f"p1_k{k}" for k in range(1, hmax + 1, 2)] + ["c0"]
    names += [f"n{i}{f}" for i in range(K) for f in "pmc"]
    return names + ["mh", "Delta"] + (["x4"] if with_x else [])


def block_slices(M, K):
    g = dict(cm.groups(M, K))
    g["Delta"] = (g["mh"][1], g["mh"][1] + 1)
    return g


def values(s, name, g):
    """block name's values in state s: a list of mp numbers"""
    if name.startswith("p1_k"):
        return list(s["ck"][int(name[4:])])
    if name == "x4":
        return [mp.mpf(s["meta"]["nodes"][4])]
    a, b = g[name]
    return s["y"][a:b]


def inputs_for(S, name, target, variant):
    """the states that feed block name for the target {D_str, n, h}, one per D (its highest h), sorted by n.
    variant 'issue': the D of ISSUE_SET only; 'ladder': every D below the target"""
    best = {}
    for s in S:
        if s["n"] >= target["n"]:
            continue
        if variant == "issue" and s["D_str"] not in ISSUE_SET[target["D_str"]]:
            continue
        if s["D_str"] not in best or s["h"] > best[s["D_str"]]["h"]:
            best[s["D_str"]] = s
    ins = sorted(best.values(), key=lambda s: s["n"])
    if name.startswith("n4") or name == "x4":
        ins = [s for s in ins if mp.mpf(s["D_str"]) >= NODE4_MIN_D]
    if name.startswith("p1_k"):
        ins = [s for s in ins if s["h"] >= int(name[4:])]
    return ins


def design(us, deg):
    """u scale and P with the polynomial's coefficients (in x = u / scale) = P * values"""
    sc = max(us)
    A = mp.matrix([[(u / sc) ** j for j in range(deg + 1)] for u in us])
    return sc, mp.inverse(A.T * A) * A.T


def weights(us, ut, deg):
    sc, P = design(us, deg)
    return [mp.fsum((ut / sc) ** i * P[i, j] for i in range(deg + 1)) for j in range(len(us))]


def coefficients(ns, V, deg):
    """each entry's polynomial coefficients (in x = u / max u): a list per power, each a list over the entries"""
    sc, P = design([1 / n for n in ns], deg)
    return [[mp.fsum(P[i, j] * v[e] for j, v in enumerate(V)) for e in range(len(V[0]))] for i in range(deg + 1)], sc


def predict(ns, V, ut, deg):
    w = weights([1 / n for n in ns], ut, deg)
    return [mp.fsum(wj * v[e] for wj, v in zip(w, V)) for e in range(len(V[0]))]


def alternatives(deg, m):
    return [(d, k) for d, k in ((deg, m - 1), (deg + 1, m)) if k >= d + 1]


def fit(ns, V, ut, deg):
    """(prediction at ut, stated spread per entry or None) from all the inputs; None if they cannot fit degree deg"""
    m = len(ns)
    if m < deg + 1:
        return None
    pred = predict(ns, V, ut, deg)
    alts = alternatives(deg, m)
    if not alts:
        return pred, None
    spr = [mp.mpf(0)] * len(pred)
    for d, k in alts:
        alt = predict(ns[-k:], V[-k:], ut, d)
        spr = [max(o, abs(p - a)) for o, p, a in zip(spr, pred, alt)]
    return pred, spr
