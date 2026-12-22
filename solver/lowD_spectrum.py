#!/usr/bin/env python3
"""Harmonic content of the low-D solutions (notes/LOW_D.md): the odd-harmonic spectrum |F_k| of the centre slope
F(tau) = sqrt(D - 2) dp/dx at x = 0, its decay rate per harmonic, and the largest harmonic-k amplitude over every field
and node (the content the tau discretisation has to carry).

    python3 lowD_spectrum.py STATE [STATE ...] [--fit=KLO:KHI] [--json=out.jsonl] [--mutate=layout|nomap]

STATE: an f64 solution (solver/data/neB_kc{kc}_..._D{D}.npy: x_K = 0.6 layout; kc read from the name) or a
double-double state (hp/data/lowD_states/*.npz, hp/data/states/*.npz). The decay rate beta is the slope of
-ln|F_k| against k by least squares over KLO <= k <= KHI (default: the odd k from 9 to the last harmonic above 1e3 times
the state's noise floor, 1e-15 for f64 and 1e-28 for double-double, relative to |F_1|). Prints per state: D, |F_1|,
|F_3|/|F_1|, beta, and |F_k| at k = 15, 23, 31, ...
--selftest [--mutate=nomap|nogp]: the same code path on planted spectra (a pure exponential e^{-beta k} with noise, and
a sum of two poles) must return the planted beta to 1%, and a planted pulse on a stretched grid its |F_k| to 1e-12 of
|F_1|; it exits non-zero if not.

A state on a stretched tau grid (meta map = [s0, L], hp/tau_map.py) holds F at theta_j = g(s_j), s_j = pi j / M. Its
harmonics in theta, those of a uniform state, are the integral of F e^{-ik theta} over theta, taken in s:
    c_k = (1/2 pi) int_0^{2 pi} F(g(s)) e^{-ik g(s)} g'(s) ds,
by the trapezoid rule on 8M points a period, with F(g(s)) from its own trigonometric interpolant in s. The integrand's
content in s ends near M + k / L (2 pi-periodic, analytic), so for k < M the rule is exact to rounding.
--mutate=nomap reads such a state as if its points were uniform, --mutate=nogp drops g' (selftest): both must fail.
A double-double state's length must be its layout's (centre, four fields per node, horizon, Delta) at its M and nodes;
--mutate=layout reads it with one node fewer and must fail.
"""
import glob
import json
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
NL = [0.02, 0.05, 0.1, 0.16, 0.23, 0.3, 0.4, 0.5, 0.6]
OVER = 8                                                  # points a period over M, for a stretched grid's integrals
GRIDS = {}


def f64_fields(path):
    from spec_long import make_long
    m = re.search(r"kc(\d+)", os.path.basename(path))
    kc = int(m.group(1)) if m else 23
    D = float(re.findall(r"D([0-9.]+)\.npy", path)[0])
    z = np.load(path)
    S = make_long(kc, D - 2, nodes=NL, Ks=60)
    if S.layout()[2] != len(z):
        raise ValueError(f"{path}: length {len(z)} is not the kc {kc} x_K 0.6 layout ({S.layout()[2]})")
    parts, _ = S.split(z[None, :])
    pars = S.parities()
    out = []
    for c, p in zip(parts, pars):
        c = c[0]
        if p == "odd":
            mk = len(S.kodd)
            amp = np.zeros(kc + 1)
            amp[S.kodd] = 2 * np.abs(c[:mk] + 1j * c[mk:])
        else:
            mk = len(S.keven) - 1
            amp = np.zeros(kc + 1)
            amp[0] = abs(c[0])
            amp[S.keven[1:]] = 2 * np.abs(c[1:1 + mk] + 1j * c[1 + mk:])
        out.append((p, amp))
    return D, kc, float(z[-1]), out, 1e-15


def theta_harmonics(full, grid, mutate=None):
    """2 |c_k| (|c_0| at k = 0) for k < M of a field given on the full period: 2M points uniform in theta (grid None),
    or at theta = g(s), s uniform, on the stretched grid [s0, L]"""
    M = len(full) // 2
    c = np.fft.rfft(full) / M
    if grid is not None and mutate != "nomap":
        import mpmath as mp
        sys.path.insert(0, os.path.join(HERE, "..", "hp"))
        from tau_map import g_and_gp
        n = OVER * M
        c[-1] /= 2                                        # the Nyquist cosine counts once
        f = np.fft.irfft(np.r_[c, np.zeros(n // 2 - M)], n) * (n / 2)
        if tuple(grid) + (n,) not in GRIDS:
            GRIDS[tuple(grid) + (n,)] = [np.array([float(v) for v in col]) for col in zip(*[
                g_and_gp(2 * mp.pi * j / n, mp.mpf(grid[0]), mp.mpf(grid[1])) for j in range(n)])]
        th, gp = GRIDS[tuple(grid) + (n,)]
        w = f * (1.0 if mutate == "nogp" else gp)
        c = np.array([np.sum(w * np.exp(-1j * k * th)) for k in range(M)]) * (2 / n)
    amp = np.abs(c[:M])
    amp[0] /= 2
    return amp


def dd_fields(path, mutate=None):
    d = np.load(path)
    zh, zl, meta = d["zh"], d["zl"], json.loads(str(d["meta"]))
    M, K = meta["M"], len(meta["nodes"]) - (mutate == "layout")
    z = zh + zl
    pars = ["odd", "even"] + ["odd", "odd", "even", "even"] * K + ["odd", "even"]
    # the centre's two fields, four per node, two at the horizon, then Delta (a tilted chart keeps this layout)
    if len(z) != len(pars) * M + 1:
        raise ValueError(f"{path}: length {len(z)} is not the layout of {K} nodes at M {M} ({len(pars) * M + 1})")
    out = []
    for j, p in enumerate(pars):
        f = z[j * M:(j + 1) * M]
        full = np.r_[f, -f] if p == "odd" else np.r_[f, f]
        out.append((p, theta_harmonics(full, meta.get("map"), mutate)))
    return meta["D"], M, float(zh[-1] + zl[-1]), out, 1e-28


def decay(amp, floor_rel, klo=None, khi=None):
    k = np.arange(len(amp))
    odd = (k % 2 == 1) & (amp > 0)
    a1 = amp[1]
    if khi is None:
        good = odd & (amp > 1e3 * floor_rel * a1)
        khi = int(k[good].max()) if good.any() else 1
    if klo is None:
        klo = 9
    sel = odd & (k >= klo) & (k <= khi)
    if sel.sum() < 3:
        return None, klo, khi
    c = np.polyfit(k[sel], np.log(amp[sel]), 1)
    return float(-c[0]), klo, khi


def planted_map(mutate=None):
    """F(theta) = sum over odd k of e^{-beta k} cos(k (theta - t0)), in closed form, on the stretched grid the walk uses
    (s0 1.94, L 0.42), at M 448 (at M 320 the grid's own truncation is 5e-11) and the pulse at t0 = s0 + 0.05:
    |F_k| = e^{-beta k} must come back"""
    import mpmath as mp
    sys.path.insert(0, os.path.join(HERE, "..", "hp"))
    from tau_map import g_and_gp
    M, grid, beta, t0 = 448, (1.94, 0.42), 0.0157, 1.99
    th = [g_and_gp(mp.pi * j / M, mp.mpf(grid[0]), mp.mpf(grid[1]))[0] for j in range(M)]
    f = np.array([float(mp.re(1 / (2 * mp.sinh(mp.mpf(beta) - 1j * (t - t0))))) for t in th])
    amp = theta_harmonics(np.r_[f, -f], grid, mutate)
    k = np.arange(1, 64, 2)
    err = np.max(np.abs(amp[k] - np.exp(-beta * k))) / math.exp(-beta)
    b, _, _ = decay(amp, 1e-28, 21, 63)
    good = err < 1e-12 and abs(b - beta) < 1e-12
    print(f"planted pulse on the stretched grid: max error of |F_k|, k 1-63, {err:.1e} of |F_1|, beta - planted "
          f"{b - beta:+.1e}  {'ok' if good else 'FAIL'}")
    return good


def selftest(mutate=None):
    ok = planted_map(mutate)
    rng = np.random.default_rng(1)
    for beta in (0.3, 0.2, 0.12):
        k = np.arange(128)
        amp = np.where(k % 2 == 1, 0.8 * np.exp(-beta * k) * (1 + 0.05 * rng.standard_normal(128)) + 1e-17, 0.0)
        b, lo, hi = decay(amp, 1e-15)
        good = abs(b - beta) < 0.01 * beta
        ok &= good
        print(f"planted e^(-{beta} k) + noise 1e-17: beta {b:.4f} over k {lo}..{hi}  {'ok' if good else 'FAIL'}")
    # control that must fire: a wrong floor (fit into the noise) biases beta low
    amp = np.where(k % 2 == 1, 0.8 * np.exp(-0.3 * k) + 1e-12, 0.0)
    b, lo, hi = decay(amp, 1e-30)
    fired = abs(b - 0.3) > 0.01 * 0.3
    ok &= fired
    print(f"control (fit window into a 1e-12 noise floor): beta {b:.4f} over k {lo}..{hi}  {'fires' if fired else 'DID NOT FIRE'}")
    sys.exit(0 if ok else 1)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
    if "selftest" in opts:
        selftest(opts.get("mutate"))
    klo = khi = None
    if "fit" in opts:
        klo, khi = (int(v) for v in opts["fit"].split(":"))
    files = []
    for a in args:
        files += sorted(glob.glob(a)) or [a]
    recs = []
    for f in files:
        D, res, Delta, fields, floor = (dd_fields(f, opts.get("mutate")) if f.endswith(".npz") else f64_fields(f))
        F = np.sqrt(D - 2) * fields[0][1]          # p1 = dp/dx at x = 0
        b, lo, hi = decay(F, floor, klo, khi)
        allmax = np.max([a[:len(F)] if len(a) >= len(F) else np.r_[a, np.zeros(len(F) - len(a))] for _, a in fields], axis=0)
        ball, _, _ = decay(allmax, floor, klo, khi)
        ks = [k for k in (15, 23, 31, 39, 47, 55, 63, 79, 95, 111, 127) if k < len(F)]
        print(f"{os.path.basename(f):34s} D {D:.6f} res {res:3d} Delta {Delta:.12f}  |F1| {F[1]:.4f}  F3/F1 {F[3] / F[1]:.4f}  "
              f"beta {b if b is None else round(b, 4)} (k {lo}..{hi})  beta_all {ball if ball is None else round(ball, 4)}  "
              + "  ".join(f"F{k} {F[k]:.1e}" for k in ks))
        recs.append(dict(file=os.path.basename(f), D=D, res=res, Delta=Delta, F1=float(F[1]), F3_F1=float(F[3] / F[1]),
                         beta=b, fit=[lo, hi], beta_all=ball, F_harm=[float(f"{v:.4e}") for v in F[1::2]],
                         all_harm=[float(f"{v:.4e}") for v in allmax[1::2]]))
    if "json" in opts:
        with open(opts["json"], "a") as fh:
            for r in recs:
                fh.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    main()
