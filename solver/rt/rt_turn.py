#!/usr/bin/env python3
"""Whether a branch of RT solutions turns back above D = 3: its arclength s against eps = sqrt(D - 3), from stored states.

    python3 solver/rt/rt_turn.py OUT.csv STATE...     states of rtshoot (`rtshoot 1`) of one solution, at one M
    python3 solver/rt/rt_turn.py --selftest           planted curves: one that turns, two that do not

Z is W = eps omega_1 and the other six fields at the nodes that all the states have, the fields at the center and at the
light cone, each by its mean square over t, and mu. L = |dZ / d ln eps| comes from the derivative at each state of the
polynomial in ln eps through it and its neighbors, two on each side (err: against one on each side). The second norm has
Delta and mu only.

At a turning point eps_f, eps = eps_f + a s^2, so (d eps / ds)^2 = 4 a (eps - eps_f) is a line in eps that meets 0 at
eps_f. Where Z goes like ln eps or eps^-p instead, (d eps / ds)^2 = (eps / L)^2 is a power of eps and meets 0 at eps = 0
only. So the column zero, where the local tangent of (d eps / ds)^2 meets 0, stays at eps_f in the first case, while
zero / eps stays constant (1/2 for ln eps, (1 + 2 p) / (2 + 2 p) for eps^-p) in the second.
"""
import csv
import struct
import sys

import numpy as np

COLS = ["eps", "D", "Delta", "mu", "deps_ds", "L", "err", "p", "zero", "zero_over_eps",
        "deps_ds_2", "L_2", "err_2", "p_2", "zero_2", "zero_over_eps_2"]


def load(path):
    L = open(path).read().split("\n")
    assert L[0] == "rtshoot 1", path
    dh, dl = map(float, L[1].split()[1:3])
    m = int(L[2].split()[1])
    nodes = [float(x) for x in L[3].split()[1:]]
    i = next(k for k, l in enumerate(L) if l.startswith("n ")) + 1
    n = int(L[i - 1].split()[1])
    z = np.array([struct.unpack(">d", bytes.fromhex(l.split()[0]))[0] for l in L[i:i + n]])
    assert n == m * (3 + 7 * len(nodes) + 4) + 1, path
    return np.sqrt((dh - 3.0) + dl), dh, m, nodes, z


def vectors(paths):
    """eps rising, D, Delta, mu and Z, one row per state"""
    S = sorted((load(p) for p in paths), key=lambda s: s[0])
    m = S[0][2]
    assert all(s[2] == m for s in S), "states of one M"
    common = sorted(set.intersection(*[set(s[3]) for s in S]))
    rows = []
    for e, _, _, nodes, z in S:
        blocks = [z[:3 * m]]
        for x in common:
            f = z[m * (3 + 7 * nodes.index(x)):][:7 * m].copy()
            f[:m] *= e
            blocks.append(f)
        blocks.append(z[m * (3 + 7 * len(nodes)):-1])
        rows.append(np.concatenate(blocks) / np.sqrt(m))
    mu = np.array([s[4][-1] for s in S])
    delta = np.array([2 * np.pi * (2 * s[4][-1] + s[4][m:2 * m].mean()) for s in S])
    print("nodes in all states", common, "of", len(S), "states at M", m)
    return np.array([s[0] for s in S]), np.array([s[1] for s in S]), delta, mu, np.column_stack([np.array(rows), mu])


def slope(x, y, half):
    """dy/dx at each x from the polynomial through the points within half places (nan nearer the ends)"""
    out = np.full(y.shape, np.nan)
    for i in range(half, len(x) - half):
        j = np.arange(i - half, i + half + 1)
        t = (x[j] - x[i]) / (x[j[-1]] - x[j[0]])
        w = np.linalg.solve(np.vander(t, increasing=True).T, np.eye(len(j))[1])
        out[i] = w @ y[j] / (x[j[-1]] - x[j[0]])
    return out


def turn(eps, Z):
    x = np.log(eps)
    L, L1 = (np.sqrt((slope(x, Z, h) ** 2).sum(1)) for h in (2, 1))
    p = -slope(x, np.log(L)[:, None], 1)[:, 0]
    zero = eps * (1 - 1 / (2 * (1 + p)))
    return dict(deps_ds=eps / np.hypot(L, eps), L=L, err=abs(L1 / L - 1), p=p, zero=zero, zero_over_eps=zero / eps)


def table(eps, D, delta, mu, Z):
    a, b = turn(eps, Z), turn(eps, np.column_stack([delta, mu]))
    out = dict(eps=eps, D=D, Delta=delta, mu=mu, **a, **{k + "_2": v for k, v in b.items()})
    return [{c: out[c][i] for c in COLS} for i in range(len(eps))]


def show(rows):
    print("     eps      Delta      mu      deps/ds       L     err     p     zero   zero/eps |  L of Delta, mu   p     zero   zero/eps")
    for r in rows:
        print(f"{r['eps']:.6f} {r['Delta']:9.6f} {r['mu']:.6f} {r['deps_ds']:.4e} {r['L']:.4f} {r['err']:.0e} {r['p']:6.3f} {r['zero']:.6f} "
              f"{r['zero_over_eps']:.4f} | {r['L_2']:.5f} {r['p_2']:6.3f} {r['zero_2']:9.6f} {r['zero_over_eps_2']:.4f}")


def selftest():
    eps = np.concatenate([np.arange(0.0031, 0.0040, 5e-5), np.geomspace(0.0041, 0.03, 25)])
    v = np.random.default_rng(1).normal(size=40)
    e_f, ok = 0.0027, True
    for name, s, want in [("turning at 0.0027", np.sqrt((eps - e_f) / 3e-3), None), ("ln eps", -0.3 * np.log(eps), 0.5),
                          ("eps^-0.13", eps ** -0.13, 1.26 / 2.26)]:
        rows = table(eps, 3 + eps ** 2, 1.9 + 0.3 * s, 0.113 + 0.001 * s, np.outer(s, v))
        low = rows[4:16]
        for k in ("zero", "zero_2"):
            if want is None:
                good = all(abs(r[k] / e_f - 1) < 2e-3 for r in low)
            else:
                good = all(abs(r[k] / r["eps"] - want) < 2e-3 for r in low)
            ok &= good
            print(f"{name} {k}: {low[0][k]:.6f} at eps {low[0]['eps']:.5f}, {low[-1][k]:.6f} at {low[-1]['eps']:.5f}: {'as planted' if good else 'WRONG'}")
    return ok


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        sys.exit(0 if selftest() else 1)
    rows = table(*vectors(sys.argv[2:]))
    show(rows)
    with open(sys.argv[1], "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(COLS)
        w.writerows([[f"{r[c]:.16g}" if c in ("eps", "D", "Delta", "mu") else "" if np.isnan(r[c]) else f"{r[c]:.8g}" for c in COLS] for r in rows])
