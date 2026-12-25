#!/usr/bin/env python3
"""Where a solved state's tail ties and its own ratios meet, to first order, and the solve there (#1326).

    python3 ladder_8up_ties.py STATE.npz [--before=STATE0.npz] [--solve=OWN.npz] [--out=TIES.json] [--kf=5] [--threads=1]
                                          [--mutate=sign]

The rule of ladder_reduce.py (with_tail) gives every ratio above harmonic 5 from p1's quotients u = (q3, q5): the ties R(u), affine
in u. A state is tied to its own ratios where u(state tied by R(u)) = u. At a solved state, or one a Newton step from it, whose step
is taken first, whatever its ties T, one Jacobian
gives dz for the change R(u(state)) - T and for each real part of u. So u* = u(state) + (1 - G)^-1 G d, where G = du(state)/du
and G d is the change of u(state) on going from T to R(u(state)). Delta at R(u*) is first order: the error is second order.

With --before, a state of the same D solved with other ties, the Jacobian's Delta and u along the change of the ties are held
against the two states', and the run exits 1 where Delta differs by over 5% or u by over 10%. --mutate=sign turns the
derivatives round and must fail. --solve takes Newton at R(u*) from the predicted state, which needs u* close to the state's, and
prints the meeting point from there. --out writes u*, Delta and the ties R(u*).
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from ladder_reduce import C  # noqa: E402
from ladder_solve import setup  # noqa: E402
from ladder_8up_same import own_tail  # noqa: E402
from ladder_8up_march import solve  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402

TOP = 23


def harmonics(parts, M):
    """p1's complex harmonics 1, 3, 5 of a state given as a list of parts"""
    p = [mp.fsum(mp.mpf(float(q[i])) for q in parts) for i in range(M)]
    return {n: mp.fsum(v * mp.expjpi(mp.mpf(n * i) / M) for i, v in enumerate(p)) for n in (1, 3, 5)}


def quotients(c):
    return [c[3] / c[1], c[5] / c[3]]


def rule(u, kf):
    """{harmonic: ratio to the one below} above kf, from u = [q3, q5]"""
    q = {3: u[0], 5: u[1]}
    for n in range(7, TOP + 1, 2):
        q[n] = q[n - 2] + (q[n - 2] - q[n - 4]) / 2
    return {n: v for n, v in q.items() if n > kf}


def ties_of(z, M, kf):
    """the state's ratios above kf, which its tail is tied by"""
    return {n: v for n, v in own_tail([C(np.array(p)) for p in z], M, kf, TOP)[1].items() if n > kf}


def delta(z):
    return mp.fsum(mp.mpf(float(p[-1])) for p in z)


def reals(u):
    return mp.matrix([u[0].real, u[0].imag, u[1].real, u[1].imag])


def meet(z, meta, kf, threads, before, mutate):
    """(dict of the first-order meeting point, predicted state there, its ties, the check's verdict or None)"""
    from multidouble import DDLu
    t0 = time.time()
    M, L = int(meta["M"]), len(z[0])
    T = ties_of(z, M, kf)
    c = setup(meta, meta["D_str"], kf, int(meta["ks"]), threads, z[0])
    c.tie_tail(T)
    zc = [C(p) for p in z]
    f0 = c.F(zc)
    J = c.J(zc)
    lu = DDLu(C(J[0]), C(J[1]))
    base = [mp.fsum(mp.mpf(float(p[i])) for p in f0) for i in range(L)]
    hi = np.array([float(v) for v in base])
    x = lu.solve(C(-hi), C(-np.array([float(v - mp.mpf(float(h))) for v, h in zip(base, hi)])))
    z = list(z) + [np.asarray(x[0]), np.asarray(x[1])]
    have = harmonics(z, M)
    u0, eps, tiny = quotients(have), mp.mpf("1e-9"), mp.mpf("1e-20")

    def along(dT):
        """(dz in two parts, dDelta, du(state)) per unit of the change dT of the ties"""
        c.tie_tail({n: T[n] + eps * dT[n] for n in T})
        f = c.F(zc)
        b = [(mp.fsum(mp.mpf(float(p[i])) for p in f) - base[i]) / eps for i in range(L)]
        hi = np.array([float(v) for v in b])
        lo = np.array([float(v - mp.mpf(float(h))) for v, h in zip(b, hi)])
        x = lu.solve(C(-hi), C(-lo))
        sign = -1 if mutate == "sign" else 1
        dz = [sign * np.asarray(x[0]), sign * np.asarray(x[1])]
        d = harmonics(dz, M)
        moved = quotients({n: have[n] + tiny * d[n] for n in (1, 3, 5)})
        return dz, delta(dz), [(a - b) / tiny for a, b in zip(moved, u0)]

    R = rule(u0, kf)
    d0 = {n: R[n] - T[n] for n in T}
    dz0, S0, g0 = along(d0)
    S, G, dzs = mp.matrix(4, 1), mp.matrix(4, 4), []
    for k in range(4):
        step = [mp.mpc(0), mp.mpc(0)]
        step[k // 2] = mp.mpc(0, 1) if k % 2 else mp.mpc(1)
        moved = rule([u0[0] + step[0], u0[1] + step[1]], kf)
        dz, S[k], g = along({n: moved[n] - R[n] for n in T})
        dzs.append(dz)
        col = reals(g)
        for i in range(4):
            G[i, k] = col[i]
    du = mp.lu_solve(mp.eye(4) - G, reals(g0))
    moves = S0 + (S.T * du)[0]
    us = reals(u0) + du
    star = [mp.mpc(us[0], us[1]), mp.mpc(us[2], us[3])]
    here = delta(z)
    pred = [[mp.mpf(0)] * L for _ in range(4)]
    whole = [mp.fsum(mp.mpf(float(q[j])) for q in z) for j in range(L)]
    for j in range(L):
        w = whole[j] + sum(mp.mpf(float(dz0[h][j])) for h in (0, 1))
        w += mp.fsum(du[k] * mp.mpf(float(dzs[k][h][j])) for k in range(4) for h in (0, 1))
        for i in range(4):
            pred[i][j] = float(w)
            w -= mp.mpf(pred[i][j])
    pred = [np.array(p) for p in pred]
    D = meta["D_str"]
    print(f"D {D}: Delta {mp.nstr(here, 30)}; the rule's ties are {mp.nstr(max(abs(v) for v in d0.values()), 3)} from the state's, "
          f"{time.time() - t0:.0f} s")
    print(f"tied to its own ratios, first order: Delta {mp.nstr(here + moves, 30)}, moved {mp.nstr(moves, 4)}, |G| "
          f"{mp.nstr(max(abs(G[i, k]) for i in range(4) for k in range(4)), 3)}", flush=True)
    ok = None
    if before:
        z0 = [np.asarray(p) for p in load_o(before)[0][:4]]
        T0 = ties_of(z0, M, kf)
        _, said, du1 = along({n: T[n] - T0[n] for n in T})
        was = here - delta(z0)
        u_was = [a - b for a, b in zip(u0, quotients(harmonics(z0, M)))]
        off = max(abs(a - b) for a, b in zip(du1, u_was)) / max(abs(v) for v in u_was)
        ok = abs(said - was) <= mp.mpf("0.05") * abs(was) and off <= mp.mpf("0.1")
        print(f"from {os.path.basename(before)}: the Jacobian gives Delta moved {mp.nstr(said, 6)}, the states {mp.nstr(was, 6)}; u off by "
              f"{mp.nstr(off, 3)}: {'ok' if ok else 'FAIL'}")
    out = dict(D=D, Delta=mp.nstr(here, 34), Delta_own=mp.nstr(here + moves, 34), moved=mp.nstr(moves, 12),
               u_star=[[mp.nstr(v.real, 34), mp.nstr(v.imag, 34)] for v in star],
               ties={str(n): [mp.nstr(v.real, 34), mp.nstr(v.imag, 34)] for n, v in rule(star, kf).items()})
    return out, pred, rule(star, kf), ok


def main(argv):
    o = dict(kf="5", threads="1", before="", out="", solve="", mutate="")
    o.update(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    path, = [a for a in argv if not a.startswith("--")]
    z8, meta = load_o(path)
    z = [np.asarray(p) for p in z8[:4]]
    kf, threads = int(o["kf"]), int(o["threads"])
    out, pred, ties, ok = meet(z, meta, kf, threads, o["before"], o["mutate"])
    if o["out"]:
        with open(o["out"], "w") as fh:
            json.dump(out, fh, indent=1)
    if o["solve"]:
        state, nF, n, _, first = solve(dict(meta), meta["D_str"], pred, kf, threads, 16, ties=ties)
        if state is None:
            print(f"NOT SOLVED at the meeting point's ties after {n} steps, first {first:.1e}")
            return 1
        save_o(o["solve"], state + [np.zeros(len(z[0]))] * 4, dict(meta, F=nF))
        print(f"SOLVED at those ties: Delta {mp.nstr(delta(state), 34)}, |F| {nF:.1e}, {n} steps, first {first:.1e}, {o['solve']}", flush=True)
        meet(state, meta, kf, threads, "", "")
    return 0 if ok is not False else 1


if __name__ == "__main__":
    mp.mp.dps = 70
    sys.exit(main(sys.argv[1:]))
