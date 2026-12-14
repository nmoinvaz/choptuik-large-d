#!/usr/bin/env python3
"""Is the top band of two solves of one D the solution's? (notes/LOW_D_FORM_S.md, section 4)

For a field of two converged states at the same D and nodes, with M_lo < M_hi: at each odd harmonic k of a window
both grids hold, the change |F_k(M_lo) - F_k(M_hi)| against |F_k(M_hi)|. The band is read as converged when the
median ratio over the window is below 0.2, and as not converged (the M_lo values dominated by an error that falls
with M) when it is above 1. Also printed: the median of |F_k(M_lo)| / |F_k(M_hi)| and e^{(M_hi - M_lo) beta}, beta
the centre pulse's decay rate (scaling.pole_fit), which is the fall of the centre's spectrum between the two
Nyquist harmonics.

Planted (`selftest`, fixed before a state was read): one state against itself with a change of 1e-3 of each harmonic
in the window reads converged; `--mutate=scale` multiplies the copy's window by 5 and must read not converged and
exit 1.

    python3 solver/lowd_form/bands.py LO.npz HI.npz [--field m_h|p1|m:0.975] [--window 21:319]
    python3 solver/lowd_form/bands.py selftest STATE.npz [--mutate=scale]
"""
import sys

import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from scaling import odd_spec, pole_fit, unpack  # noqa: E402


def field(path, name):
    meta, M, nodes, p1, c0, nd, mh, ah, Delta = unpack(path)
    if name == "m_h":
        return mh, p1
    if name == "p1":
        return p1, p1
    fld, x = name.split(":")
    i = int(np.argmin(np.abs(nodes - float(x))))
    return nd[i, {"p": 0, "m": 1}[fld]], p1


def compare(f_lo, f_hi, lo, hi):
    ka, Fa = odd_spec(f_lo)
    kb, Fb = odd_spec(f_hi)
    ks = [k for k in ka if lo <= k <= hi and k in set(kb)]
    ia = [list(ka).index(k) for k in ks]
    ib = [list(kb).index(k) for k in ks]
    change = float(np.median(np.abs(Fa[ia] - Fb[ib]) / np.abs(Fb[ib])))
    size = float(np.median(np.abs(Fa[ia]) / np.abs(Fb[ib])))
    return change, size


def verdict(change):
    return "converged" if change < 0.2 else ("not converged" if change > 1 else "undecided")


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    lo, hi = (int(v) for v in opt.get("window", "21:319").split(":"))
    name = opt.get("field", "m_h")
    if args[0] == "selftest":
        f, _ = field(args[1], name)
        k, F = odd_spec(f)
        rng = np.random.default_rng(11)
        G = np.zeros(len(f) + 1, complex)
        G[1::2] = F * len(f)
        win = (k >= lo) & (k <= hi)
        G[1::2][win] *= 1 + 1e-3 * (rng.standard_normal(win.sum()) + 1j * rng.standard_normal(win.sum()))
        if opt.get("mutate") == "scale":
            G[1::2][win] *= 5
        g = np.fft.irfft(G, n=2 * len(f))[:len(f)]
        change, size = compare(g, f, lo, hi)
        v = verdict(change)
        print(f"planted copy{' (window x5)' if opt.get('mutate') == 'scale' else ''}: median change {change:.2e}, "
              f"size ratio {size:.2f}: {v}")
        return 0 if v == "converged" else 1
    f_lo, p1_lo = field(args[0], name)
    f_hi, p1_hi = field(args[1], name)
    change, size = compare(f_lo, f_hi, lo, hi)
    g, beta, th = pole_fit(p1_hi)
    dM = len(f_hi) - len(f_lo)
    print(f"{name} k {lo}-{hi}: median |change| / |F(M_hi)| {change:.2f} ({verdict(change)}); median "
          f"|F(M_lo)| / |F(M_hi)| {size:.2f}; e^(dM beta) = e^({dM} x {beta:.4f}) = {np.exp(dM * beta):.2f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
