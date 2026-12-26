#!/usr/bin/env python3
"""A solved state of the sixth echoing solution (#1326) solved again on more points in tau, with one Jacobian.

    python3 sixth_grid.py STATE.npz OUT.npz --M 48 [--kf 5 --threads 2 --ks N --it 200 --warm 0|1 --mutate none|ties] [--allow_unraw]
    python3 sixth_grid.py STATE.npz OUT.json --ks_check=650 [--threads 1] [--allow_unraw]

The state is resampled to --M points (Moebius parameter of the horizon series 0, sixth_walk.py's prep) and its harmonics above
--kf are tied by its own ratios. The solve is ladder_reduce.py's Lyapunov-Schmidt reduction with every factor frozen: the
Jacobian is taken once (with its quad-double columns, minutes at M 48; after two steps once more where the start has fewer
points), U and V are its k = kf + 1 weakest left and right directions, and the bordered system F(z) + U s = 0,
V.(w (z - z0)) = t is iterated with those factors on quad-double residuals. ds/dt, k by k, comes from the same factors and is
held too: s = 0 does not depend on it, only the speed. The outer iteration t <- t - (ds/dt)^-1 s ends at a step of 1e-10 or
less. The inner steps are mixed (Anderson), a direction the factors correct slowly is added to them, and an inner iteration
whose s has settled ends. All this needs a start close to the solution: the horizon rows are strongly quadratic in the highest
harmonics, so from a state with another grid or other ties the iteration fails (exit 1) and ladder_8up_double.py is the way.
Where the solution's own ties then differ from those used by more than 1e-9, it is solved again with them. OUT.npz and
OUT.npz.jsonl are ladder_solve.py's state and record, so that fourth_solution_low.py reads them. --mutate=ties multiplies the
first tie by 1.1: the run then converges to another Delta, or not at all, which the comparison with the unmutated run shows.
--ks_check solves nothing: it writes how far the horizon rows of STATE move between its own horizon series and one of that many
terms, and exits 1 above 1e-25 (at D 63 a series of 30 terms must fail).
"""
import argparse
import hashlib
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from form_s import make_solver_s, resample_s  # noqa: E402
from ladder_reduce import C, Reduced, move  # noqa: E402
from ladder_solve import setup  # noqa: E402
from ladder_8up_full import delta  # noqa: E402
from ladder_8up_same import own_tail  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402

TOP = 23


class Frozen:
    """ladder_reduce.py's reduced system of c at z with its factors held: inner() solves for z and s at a given t. The frozen
    iteration is accelerated by Anderson's mixing of the last steps (D. G. Anderson, J. ACM 12 (1965) 547), which the slow
    direction of two almost equal roots needs: a residual costs seconds at M 48, a Jacobian minutes"""

    def __init__(self, c, z, k, depth=8):
        from multidouble import DDLu
        self.r = Reduced(c, z, None, k)
        B = self.r.border(z)
        self.lu, self.k, self.L, self.depth = DDLu(*B), k, c.L, depth
        E = np.zeros((c.L + k, k))
        E[c.L:] = np.eye(k)
        self.S = np.asarray(self.lu.solve(C(E), C(0 * E))[0])[c.L:]
        self.W, self.z0, self.bad = np.append(self.r.w, np.ones(k)), z, []

    def along(self, z, v, h):
        """J(z) v by central differences of the quad-double residual, exact for a quadratic"""
        o, zero = np.zeros(self.L), (np.zeros(self.k), np.zeros(self.k))
        up, down = self.r.F(move(z, h * v, o), zero), self.r.F(move(z, -h * v, o), zero)
        return sum((np.asarray(a) - np.asarray(b)) / (2 * h) for a, b in zip(up, down))

    def solve(self, z, rhs_hi, rhs_lo):
        """the factors' solve, the Jacobian's change along the slow directions added to them (Sherman-Morrison-Woodbury)"""
        d = self.lu.solve(C(rhs_hi), C(rhs_lo))
        if not self.bad:
            return np.asarray(d[0]), np.asarray(d[1])
        L, n = self.L, len(self.bad)
        U, T = np.zeros((L + self.k, n)), np.zeros((L + self.k, n))
        for i, (v, at0) in enumerate(self.bad):
            U[:L, i] = self.along(z, v, 1e-13) - at0
            T[:L, i] = v / (v @ v)
        Z = np.asarray(self.lu.solve(C(U), C(0 * U))[0]).reshape(L + self.k, n)
        y = np.asarray(d[0]) + np.asarray(d[1])
        return y - Z @ np.linalg.solve(np.eye(n) + T.T @ Z, T.T @ y), np.zeros(L + self.k)

    def slow_direction(self, z, w, rounds=12):
        """the direction the frozen step corrects least: power iteration on 1 - B0^-1 B(z), the bordered matrices. Returns its
        rate, near 1 for a direction in which the factors' derivative is far from the true one"""
        L = self.L
        w, rate = w / np.linalg.norm(w), 0.0
        for _ in range(rounds):
            Jw = np.append(self.along(z, w, 1e-13), (self.r.w[:, None] * self.r.V).T @ w)
            if self.bad:
                got = self.solve(z, Jw, 0 * Jw)[0]
            else:
                got = np.asarray(self.lu.solve(C(Jw), C(0 * Jw))[0])
            new = w - got[:L]
            rate, w = float(new @ w), new / np.linalg.norm(new)
        return w, rate

    def inner(self, z, s, t, it_max, say):
        """(z, s, |F|, last step, whether it converged) or None where it fails. Converged: |F| <= TOL (1e-30), a step of 1e6 TOL, or s
        settled to 1e-3 while |F| no longer halves"""
        r, L, W = self.r, self.L, self.W
        zref, sref = z, s
        where = lambda z, s: np.append(sum(np.asarray(a) - np.asarray(b) for a, b in zip(z, zref)),   # noqa: E731
                                       (s[0] - sref[0]) + (s[1] - sref[1]))
        f, X, G, best, kept, seen = r.F(z, s), [], [], np.inf, None, []
        added = 0
        for it in range(it_max):
            t0 = time.time()
            nF = float(np.abs(np.asarray(f[0])).max())
            g = r.along(z) - t
            g = np.where(np.abs(g) <= 1e-16 * np.maximum(1.0, np.abs(t)), 0.0, g)
            dh, dl = self.solve(z, -np.append(np.asarray(f[0]), g), -np.append(np.asarray(f[1]), 0 * g))
            big = float(np.abs(r.w * dh[:L]).max())
            if not np.isfinite(big) or big > 1e-2:
                return None
            X.append(W * where(z, s))
            G.append(W * dh)
            X, G = X[-self.depth:], G[-self.depth:]
            mixed = 0
            if len(G) > 1:
                dX = np.array([b - a for a, b in zip(X, X[1:])]).T
                dG = np.array([b - a for a, b in zip(G, G[1:])]).T
                size = np.linalg.norm(dG, axis=0)
                size[size == 0] = 1.0
                gamma = np.linalg.lstsq(dG / size, G[-1], rcond=1e-10)[0] / size
                corr = (dX + dG) @ gamma / W
                if np.abs(W[:L] * corr[:L]).max() <= max(100 * big, 1e-9):    # near a double root far more than the step
                    dh, mixed = dh - corr, len(gamma)
                else:
                    X, G = X[-1:], G[-1:]
            q = 1.0
            if self.bad and len(seen) > 1 and 0.15 <= nF / seen[-2][0] <= 0.35:
                q = 2.0                                                # two almost equal roots: Schroeder's step for a double one
            new = s[0] + q * dh[L:]
            low = (s[0] - new) + q * dh[L:] + s[1] + q * dl[L:]
            hi = new + low
            z, s = move(z, q * dh[:L], q * dl[:L]), (hi, (new - (hi - (hi - new))) + (low - (hi - new)))
            f = r.F(z, s)
            top = float(np.abs(np.asarray(f[0])).max())
            print(f"    {say} it {it}: |F| {nF:.2e}, step {big:.1e}, mixed {mixed}, then |F| {top:.1e}, |s| {np.abs(s[0]).max():.3e}, "
                  f"Delta {mp.nstr(delta(z), 20)}, {time.time() - t0:.0f} s", flush=True)
            if top <= TOL or float(np.abs(W * dh)[:L].max()) <= TOL * 1e6:
                return z, s, top, big, True
            seen.append((top, s[0]))
            stalled = len(seen) >= 6 and min(v for v, _ in seen[-5:]) > 0.5 * min(v for v, _ in seen[:-5])
            if stalled and len(self.bad) < 3 and (not added or it - added >= 8):
                v, rate = self.slow_direction(z, dh[:L] if np.any(dh[:L]) else np.ones(L))
                print(f"    {say}: the slow direction's rate {rate:.4f}", flush=True)
                if rate > 0.3:
                    self.bad.append((v, self.along(self.z0, v, 1e-13)))
                    X, G, seen, added = [], [], [(top, s[0])], it
                    continue
            # at a t away from the solution the pair of roots can be complex: |F| has a floor and s is settled
            if stalled and it - added >= 8 and len(seen) > 8 and np.abs(seen[-1][1] - seen[-6][1]).max() <= 1e-2 * np.abs(seen[-1][1]).max():
                return z, s, top, big, True
            if big > 1e-7 and it > 3 and top > 10 * best:
                return z, s, top, big, False
            if top < best:
                best, kept = top, (z, s)
            elif mixed and not top <= 100 * best:                             # the mixing overshot: back to the best point
                (z, s), X, G = kept, [], []
                f = r.F(z, s)
        return z, s, float(np.abs(np.asarray(f[0])).max()), big, False


TOL = 1e-30


def cached_J(c, path):
    """c.J backed by a file: a restart at the same state and ties does not build the Jacobian again"""
    plain_J = c.J

    def J(z):
        key = hashlib.sha256(repr((c.D_str, c.M, c.kw, [np.asarray(q).tobytes() for q in z[:4]],
                                   [np.asarray(q).tobytes() for q in c.tie or []])).encode()).hexdigest()
        file = f"{path}.{key[:12]}.J.npz"
        if os.path.exists(file):
            with np.load(file) as d:
                return d["hi"], d["lo"]
        t0 = time.time()
        j = plain_J(z)
        print(f"  Jacobian {time.time() - t0:.0f} s", flush=True)
        np.savez(file, hi=j[0], lo=j[1])
        return j

    c.J = J


def solve(c, z, k, it_max, say, warm=False, depth=0, shift=0.0, cap=0.0):
    """(z, |F|, last outer step, the factors) at s(t) = 0 from z, or None. A start whose top harmonics are still 0 (resampled
    from fewer points) gives a Jacobian that is wrong along several directions, so after two steps it is taken once more"""
    if warm:
        got = Frozen(c, z, k).inner(z, (np.zeros(k), np.zeros(k)), np.zeros(k), 2, f"{say} warm")
        if got is None:
            return None
        z = got[0]
    fr = Frozen(c, z, k)
    s, t, fresh = (np.zeros(k), np.zeros(k)), np.zeros(k), True
    if shift:
        t = np.full(k, shift)
        z = move(z, (fr.r.V @ t) / fr.r.w, np.zeros(c.L))
    hist, bigs = [], []
    for n in range(it_max):
        got = fr.inner(z, s, t, it_max, f"{say} t{n}")
        if got is None:
            return None
        z, s, nF, step, good = got
        if not good:
            if fresh:
                return None
            fr, fresh = Frozen(c, z, k), True
            s, t, hist, bigs = (np.zeros(k), np.zeros(k)), np.zeros(k), [], []
            continue
        fresh = False
        scale = np.abs(fr.S).max(axis=1)
        dt = -np.linalg.solve(fr.S / scale[:, None], s[0] / scale)
        big = float(np.abs(dt).max())
        print(f"  {say} |t| {np.abs(t).max():.3e}: |s| {np.abs(s[0]).max():.1e}, next step {big:.1e}, Delta "
              f"{mp.nstr(delta(z), 20)}, |F| {nF:.1e}", flush=True)
        bigs.append(big)
        floor = len(bigs) >= 15 and max(bigs[-15:]) <= 1e-5 and min(bigs[-15:]) >= 0.7 * max(bigs[-15:])
        if big <= 1e-10 or floor:
            if floor:
                print(f"  {say}: the outer step stays within {min(bigs[-15:]):.1e}-{max(bigs[-15:]):.1e}, its floor from s at {np.abs(s[0]).max():.0e}", flush=True)
            return z, nF, big, fr
        if cap and big > cap:
            dt = dt * (cap / big)
        elif big > 1e-2:
            return None
        if depth:
            hist = (hist + [(t, dt)])[-(depth + 1):]
            if len(hist) > 1:
                dT = np.array([b[0] - a[0] for a, b in zip(hist, hist[1:])]).T
                dR = np.array([b[1] - a[1] for a, b in zip(hist, hist[1:])]).T
                g = np.linalg.lstsq(dR, dt, rcond=None)[0]
                mixed = dt - (dT + dR) @ g
                if np.abs(mixed).max() <= 10 * big:
                    dt = mixed
        t = t + dt
        z = move(z, (fr.r.V @ dt) / fr.r.w, np.zeros(c.L))
    return None


def ties(z, M, kf):
    return {n: v for n, v in own_tail([C(np.asarray(p)) for p in z], M, kf, TOP)[1].items() if n > kf}


def ks_check(state, out, ks2, threads, bar=1e-25):
    """how far the horizon rows of a solved state move between its own horizon series and one of ks2 terms; exit 1 over bar"""
    z8, meta = load_o(state)
    M, K, ks = int(meta["M"]), len(meta["nodes"]), int(meta["ks"])
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    rows = {}
    for n in (ks, ks2):
        solver = make_solver_s(D, M, meta["nodes"], segs=meta["segs"], mob=float(meta.get("hmob", 0.0) or 0.0),
                               kfreeze=meta.get("kfreeze", 13), kt=int(meta.get("kt", 36)), kc=int(meta["kc"]), ks=n, threads=threads)
        rows[n] = [np.asarray(q)[K * 3 * M:(K + 1) * 3 * M] for q in solver.residual_s(z8)]
    moved = float(np.abs(sum(a - b for a, b in zip(rows[ks], rows[ks2]))).max())
    rec = dict(state=os.path.basename(state), D=meta["D_str"], M=M, last_node=meta["nodes"][-1], ks=ks, ks2=ks2, moved=moved,
               horizon_F=float(np.abs(rows[ks][0] + rows[ks][1]).max()))
    with open(out, "w") as f:
        json.dump(rec, f)
    print(f"D {rec['D']}, M {M}, last node {rec['last_node']}: horizon rows move by {moved:.1e} from ks {ks} to {ks2} "
          f"(all its rows, imposed or not, |F| {rec['horizon_F']:.1e}): {'PASS' if moved <= bar else 'FAIL'}", flush=True)
    return 0 if moved <= bar else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("out")
    for name, value in (("M", 48), ("kf", 5), ("threads", 2), ("ks", 0), ("it", 200), ("ks_check", 0)):
        ap.add_argument(f"--{name}", type=int, default=value)
    ap.add_argument("--mutate", default="none", choices=["none", "ties"])
    ap.add_argument("--anderson", type=int, default=0, help="depth of Anderson mixing on the outer loop's t (0: plain Newton steps)")
    ap.add_argument("--tol_in", type=float, default=1e-30, help="the inner solve's |F| (its step: 1e6 times this) at which it stops")
    ap.add_argument("--turns", type=int, default=3, help="most re-solves with the solution's own ties")
    ap.add_argument("--damp", type=float, default=1.0, help="the share of the ties' change taken at each turn")
    ap.add_argument("--shift", type=float, default=0.0, help="moves the start by this along every direction of V: a solved state must come back to its own Delta")
    ap.add_argument("--tcap", type=float, default=0.0, help="the most the outer step may move t (0: no cap, and a step over 1e-2 fails the solve)")
    ap.add_argument("--warm", type=int, default=0, help="1: take the Jacobian again after two steps, as for a state resampled to --M")
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    mp.mp.dps = 70
    global TOL
    TOL = a.tol_in
    require_raw(a.out, allow=a.allow_unraw)
    if a.ks_check:
        return ks_check(a.state, a.out, a.ks_check, a.threads)
    t0 = time.time()
    z8, meta = load_o(a.state)
    M0, M, K = int(meta["M"]), a.M, len(meta["nodes"])
    if M0 != M:
        z8, meta = resample_s(z8, M0, M, K), dict(meta, M=M, hmob=0.0)
    z = [C(np.asarray(p)) for p in z8[:4]]
    start = delta(z)
    D, ks = meta["D_str"], a.ks or int(meta["ks"])
    held = ties(z, M, a.kf)
    if a.mutate == "ties":
        held[min(held)] *= mp.mpf("1.1")
    c = setup(meta, D, a.kf, ks, a.threads, z[0])
    c.tie_tail(held)
    cached_J(c, a.out)
    print(f"D {D}, M {M0} -> {M}, kf {a.kf}, ks {ks}, from {os.path.basename(a.state)}: Delta {mp.nstr(start, 20)}", flush=True)
    apart = None
    for turn in range(a.turns):
        got = solve(c, z, a.kf + 1, a.it, f"ties {turn}", warm=turn == 0 and (M0 < M or bool(a.warm)), depth=a.anderson, shift=a.shift if turn == 0 else 0.0, cap=a.tcap)
        if got is None:
            print(f"NOT SOLVED D {D}: the iteration fails, {time.time() - t0:.0f} s", flush=True)
            return 1
        z, nF, step, fr = got
        now = ties(z, M, a.kf)
        apart = max(float(abs(now[n] - held[n]) / max(abs(now[n]), abs(held[n]), mp.mpf(10) ** -60)) for n in held) if held else 0.0
        print(f"  Delta {mp.nstr(delta(z), 34)}, |F| {nF:.1e}, ties {apart:.1e} from the solution's own", flush=True)
        if apart <= 1e-9 or a.mutate == "ties":
            break
        held = {n: held[n] + mp.mpf(a.damp) * (now[n] - held[n]) for n in held}
        c.tie_tail(held)
    if apart > 1e-6 and a.mutate != "ties" and a.turns > 1:
        print(f"NOT SOLVED D {D}: the ties are still {apart:.1e} from the solution's own after {a.turns} turns, {time.time() - t0:.0f} s", flush=True)
        return 1
    L = c.L
    e = np.zeros(L + a.kf + 1)
    e[L - 1] = 1.0
    gain = float(np.abs(np.asarray(fr.lu.solve(C(e), C(0 * e), transpose=True)[0])).sum())
    amp = c.amp(z)
    rec = dict(D=D, M=M, kf=a.kf, ks=ks, Delta=mp.nstr(delta(z), 40), A=abs(amp[1]), h={k: abs(v) for k, v in amp.items()}, F=nF,
               gain=gain, utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), step=step, ties_apart=apart,
               start=os.path.basename(a.state), from_Delta=mp.nstr(start, 40), method="sixth_grid", mutate=a.mutate,
               seconds=round(time.time() - t0))
    m = {k: meta[k] for k in ("M", "nodes", "kt", "kc", "form", "hmob") if k in meta}
    m.update(D=float(c.D), D_str=D, ks=ks, kfreeze=a.kf, segs=c.segs, F=nF, solved=True, plan_tol=1e-38, parts=4, source="sixth_grid.py")
    save_o(a.out, list(z) + [np.zeros(c.L)] * 4, m)
    with open(a.out + ".jsonl", "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    print(f"SOLVED D {D}, M {M}, kf {a.kf}: Delta {rec['Delta']}, change from {M0} points {mp.nstr(delta(z) - start, 5)}, "
          f"|F| {nF:.1e}, {rec['seconds']} s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
