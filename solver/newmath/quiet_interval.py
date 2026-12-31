#!/usr/bin/env python3
"""quiet_interval.py: the reversals of the scalar in solutions 2, 3 and 4 at low D, and the quiet interval after them
(#1326; notes/QUIET_INTERVAL.md).

The frame field of the scalar at the center is F = dphi/dln T, T the proper time left there, in this repository's
normalization Ric = 2n dphi dphi (the static scale-invariant solution has |F| = 1/sqrt 2).

    RT state (rtshoot, notes/RT_FORMULATION.md):  N = e^(-zeta(t, 0)),  dln N/dt = -(mu + d3/2),  T = int_t^inf N dt,
        F = -(d4 / (2 sqrt 2)) T / N.
    polar state (hp):  dtau_proper = c0 e^(-tau) dtau at the center,  dphi/dtau_proper = e^tau p1,  so F = -Q p1,
        Q = e^tau int_tau^inf c0 e^(-tau') dtau'.

Both are periodic in u = ln T with period Delta.  The overall sign of phi and the origin of u are free.

    quiet_interval.py clock RT.rts HP.npz [--out=CSV] [--mutate=sign|norm]
        F(ln T) of one solution from the two programs; exit 1 if they differ by more than 1e-6.
        sign: the oscillating part of dln N/dt with the opposite sign (the mean, and so Delta, unchanged).
        norm: F without the sqrt 2 between the RT scalar and this repository's.

The command that writes quiet_interval.csv (from the repository root; RAW = the raw-data repository, choptuik-large-d-raw):
    quiet_interval.py clock RAW/I1328-modes-dh170/got/d4_M48.rts \\
        RAW/T45-win/hp/data/lowD_states/d4hm15_D4.0000_M192.npz --out=solver/newmath/quiet_interval.csv
Float64 only; no 80-bit longdouble.  Needs numpy.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "rt"))

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
MUT = kw.get("mutate")
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
NQ = 4096


def trig(f, x, period, anti=False):
    """values at x of the trigonometric interpolant of f, given on len(f) uniform points of one period (anti: f(x + period) = -f)"""
    M = len(f)
    tg = 2 * np.pi * np.arange(M) / M
    G = np.fft.fft(f * np.exp(-0.5j * tg) if anti else f.astype(complex)) / M
    k = np.fft.fftfreq(M, 1.0 / M) + (0.5 if anti else 0.0)
    y = np.exp(2j * np.pi * np.outer(x / period, k)) @ G
    return y.real


class Clock:
    """the center of an RT state: proper time on a fine grid of one t period [0, 2 pi)"""

    def __init__(s, st, mutate=None):
        s.st, s.a = st, st["Delta"] / (4 * np.pi)
        s.t = 2 * np.pi * np.arange(NQ) / NQ
        d3 = st["f"]["d3"][0.0]
        M = len(d3)
        k = np.fft.fftfreq(M, 1.0 / M)
        G = np.fft.fft(d3 - d3.mean()) / M
        G[1:] /= 1j * k[1:]
        G[0] = 0.0
        if M % 2 == 0:
            G[M // 2] = 0.0
        sg = 0.5 if mutate == "sign" else -0.5
        lnp = sg * (np.exp(1j * np.outer(s.t, k)) @ G).real
        s.p = np.exp(lnp)                                   # N = e^(-a t) p
        kq = np.fft.fftfreq(NQ, 1.0 / NQ)
        s.q = np.fft.ifft(np.fft.fft(s.p) / (s.a - 1j * kq)).real       # T = e^(-a t) q

    def lnT(s):
        return -s.a * s.t + np.log(s.q)


def F_of_u_rt(st, mutate=None):
    """harmonics of F in u = ln T (period Delta), from an RT state"""
    c = Clock(st, mutate)
    Delta = st["Delta"]
    norm = 2.0 if mutate == "norm" else 2 * np.sqrt(2.0)
    d4 = trig(st["f"]["d4"][0.0], c.t, 2 * np.pi, anti=True)
    F = -(d4 / norm) * c.q / c.p
    t = np.concatenate([c.t, c.t + 2 * np.pi])
    F = np.concatenate([F, -F])
    u = np.concatenate([c.lnT(), c.lnT() - 2 * np.pi * c.a])
    w = np.tile(c.p / c.q, 2)                               # -du/dt
    return lambda k: np.exp(-2j * np.pi * np.outer(k, u) / Delta) @ (F * w) * (4 * np.pi / len(t)) / Delta


def load_polar(path):
    z = np.load(path, allow_pickle=True)
    meta = json.loads(str(z["meta"]))
    M = meta["M"]
    v = z["zh"] + z["zl"]
    return dict(M=M, D=meta["D"], p1=v[:M], c0=v[M:2 * M], Delta=float(v[-1]))


def F_of_u_polar(st):
    """harmonics of F in u = ln T (period Delta), from a polar state (p1 odd, c0 even on the half tau grid)"""
    Delta, om = st["Delta"], 2 * np.pi / st["Delta"]
    c0h, p1h = st["c0"], st["p1"]
    c0 = np.concatenate([c0h, c0h])
    p1 = np.concatenate([p1h, -p1h])
    M = len(c0)
    tau = Delta * np.arange(NQ) / NQ
    k = np.fft.fftfreq(M, 1.0 / M)
    C = np.fft.fft(c0) / M
    C[M // 2] = 0.0
    E = np.exp(1j * om * np.outer(tau, k))
    c = (E @ C).real
    Q = (E @ (C / (1 - 1j * om * k))).real
    F = -Q * trig(p1, tau, Delta)
    u = -tau + np.log(Q)
    w = c / Q                                               # -du/dtau
    return lambda j: np.exp(-2j * np.pi * np.outer(j, u) / Delta) @ (F * w) / NQ


def aligned(harm, kmax):
    """harmonics -kmax..kmax with the origin of u chosen so that the first one is real and positive"""
    k = np.arange(-kmax, kmax + 1)
    G = harm(k)
    return k, G * np.exp(-1j * k * np.angle(G[kmax + 1]))


def clock(rt_path, hp_path, out=None, mutate=None):
    from rt_limit import load_state
    rt, hp = load_state(rt_path), load_polar(hp_path)
    assert rt["D"] == hp["D"], (rt["D"], hp["D"])
    kmax = 4 * min(rt["M"], 48)
    k, Gr = aligned(F_of_u_rt(rt, mutate), kmax)
    _, Gh = aligned(F_of_u_polar(hp), kmax)
    u = np.linspace(0, 1, 2000, endpoint=False)
    E = np.exp(2j * np.pi * np.outer(u, k))
    Fr, Fh = (E @ Gr).real, (E @ Gh).real
    diff = np.abs(Fr - Fh).max()
    dD = abs(rt["Delta"] - hp["Delta"])
    print(f"D {rt['D']}: Delta RT {rt['Delta']:.14f}, polar {hp['Delta']:.14f}, difference {dD:.1e}")
    print(f"max |F|: RT {np.abs(Fr).max():.10f}, polar {np.abs(Fh).max():.10f};  "
          f"largest even harmonic: RT {np.abs(Gr[k % 2 == 0]).max():.1e}, polar {np.abs(Gh[k % 2 == 0]).max():.1e}")
    ok = diff <= 1e-6
    print(f"{'PASS' if ok else 'FAIL'} clock: max |F_RT(ln T) - F_polar(ln T)| = {diff:.2e} (bar 1e-6)"
          + (f"  [mutate={mutate}]" if mutate else ""))
    if out and not mutate:
        rows = [("clock", 1, rt["D"], "Delta_rt", rt["Delta"]), ("clock", 1, rt["D"], "Delta_polar", hp["Delta"]),
                ("clock", 1, rt["D"], "max_F_rt", np.abs(Fr).max()), ("clock", 1, rt["D"], "max_F_polar", np.abs(Fh).max()),
                ("clock", 1, rt["D"], "max_diff_F", diff)]
        for j in (1, 3, 5, 7):
            i = kmax + j
            rows += [("clock", 1, rt["D"], f"abs_F{j}_rt", abs(Gr[i])), ("clock", 1, rt["D"], f"abs_F{j}_polar", abs(Gh[i]))]
        write(out, rows)
    return 0 if ok else 1


def write(out, rows):
    """replace the rows of the sections in `rows`, keep the others"""
    head = "section,solution,D,name,value\n"
    old = open(out).readlines()[1:] if os.path.exists(out) else []
    new = {r[0] for r in rows}
    with open(out, "w") as f:
        f.write(head)
        f.writelines(l for l in old if l.split(",")[0] not in new)
        f.writelines(f"{s},{n},{D},{name},{float(v):.12g}\n" for s, n, D, name, v in rows)
    print("wrote", out)


if __name__ == "__main__":
    if ARGS[:1] == ["clock"] and len(ARGS) == 3:
        assert MUT in (None, "sign", "norm"), MUT
        sys.exit(clock(ARGS[1], ARGS[2], kw.get("out"), MUT))
    sys.exit(__doc__)
