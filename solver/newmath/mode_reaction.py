#!/usr/bin/env python3
"""mode_reaction.py: the shift map at finite D and the metric's reaction on it (#1326; notes/MODE_REACTION.md).

A test field u on the background (mode_tones_finite.py's equation) gives p = D^2 u + kappa a, and the metric perturbation g follows from the constraint
(mode_finite.py's eps equation, g(0) = 0), with a_s = (kappa^2 a + kappa D f - f D kappa)/2, f = D u and D a = -kappa f / 2 at u = 0.  The linearized wave equation then reads
    rho1(u) = D^2 tau(u) + e R(u),     tau(u) = D^2 u - (1 + e) u_s - 2 e T u_s - e u E u_s,
and the rates of the solution are the roots of rho1, at lam = lam_test + 2.  On the powers of v = u/(u + a) and the odd harmonics |mu| <= M.

    mode_reaction.py rates STATE [--J=40 --M=17 --lam=... --scale=1]  roots of rho1 near each --lam (a list, mode rates), scale x e R
    mode_reaction.py check [--states=DIR --rates]                     the constraint holds, e = 0 equals the test field's operator, with --rates the steady rate of s2 D 18.058; exit 1 when one fails
    mode_reaction.py chain SOL D [--J --M --scales=0,1 --out=CSV]     the steady rate and the pair against the solved ones
    mode_reaction.py slope SOL D [--J --M --out=CSV]                  (rate at scale 1 - rate at scale 0) / e against FRONT_SLOPE.md's a1
    mode_reaction.py cross --in=CSV,CSV --out=CSV                       the D where the first pair's sq at scale 1 crosses zero, by a line and a parabola through the lowest D
    mode_reaction.py pair SOL D [--harms=0,2,-1 --steps=0,0.5,1 --out=CSV]  the first pair, continued in the scale of the reaction, for each harmonic cut
The explicit e terms of the reaction are switched off one at a time with --off=pz,f1,lop,dw,ze (mode_tones_finite.py ablate's names).
--harm=H keeps only the harmonics |h| <= H of every background series (H = 0: the echo means, with Y, Z, W, which are odd, at zero).
Controls (--mutate=): mom (the constraint with 1 + e), sign (the kappa f term of g with the other sign), noeps (drops the eps term of the wave equation), nog (g = 0), avgc (acts only inside --harm/--harms: the cut's echo-mean coefficients scrambled).
Tables (stored in this directory; made on dh610 with J 60, M 13 unless the row says otherwise, by the commands above, with --out):
    mode_reaction_rates.csv       chain SOL D for solutions 2, 3 (J 60, 100) and rates STATE, solution 4 at J 110, M 13 to 29 (M 21, 25, 29 on another machine, the rest of the row filled from its log)
    mode_reaction_slope.csv       slope SOL D, solution 2 at D 1468.42, 371.121, 167.939 (J 60, M 17), and --mutate=sign at D 1468.42
    mode_reaction_pairs.csv       pair 2 D --harms=... and --off=... and --mutate=avgc at D 20.4744, 23.8003, 28.5071
    mode_reaction_cross.csv       cross --in=<pair CSVs> --out=mode_reaction_cross.csv
Numerical evidence.  Float64, dense matrices; needs the states of mode_finite.py."""
import csv
import os
import sys

import numpy as np
import scipy.linalg as sl

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "solver", "inner_conv"))
sys.path.insert(0, HERE)
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
HARM = int(KW["harm"]) if "harm" in KW else None
OFF = set(KW.get("off", "").split(","))
assert MUT in (None, "sign", "noeps", "nog", "mom", "avgc")
assert OFF <= {"", "pz", "f1", "lop", "dw", "ze"}
_argv, sys.argv = sys.argv, [sys.argv[0]]
import mode_finite as MF  # noqa: E402
sys.argv = _argv

SIGMA = 0.5


def inv_series(c, L):
    """the series 1/c in the powers of v and the harmonics |mu| <= L (c[0] = 1 at mu = 0)"""
    ctr = slice(L, 3 * L + 1)
    out = np.zeros_like(c)
    out[0, L] = 1
    for k in range(1, len(c)):
        out[k] = -sum(np.convolve(c[i], out[k - i])[ctr] for i in range(1, k + 1))
    return out


class RX:
    """the operators of one state on the block (J, M) with the scale s of the powers"""

    def __init__(self, path, J, M, s=None, D=None, e_scale=1.0):
        st = MF.State(path, D=D)
        self.st, self.J, self.M = st, J, M
        L, a, w = st.L, st.a, st.w
        self.e = st.e * e_scale
        self.e1 = self.e / (1 - self.e)
        self.a, self.w, self.L = a, w, L
        self.s = round(0.85 * min(MF.rho_of(st, J), 1.0), 4) if s is None else s
        s = self.s
        Jn = J + 1
        self.Jn = Jn
        bg = st.series(J)
        if HARM is not None:
            keep = np.abs(np.arange(-L, L + 1)) <= HARM
            for key in list(bg):
                bg[key] = bg[key] * keep[None, :]
            if MUT == "avgc":
                bg["c"][1:, L] = 0.0
        bg["Y2"] = np.array([sum(np.convolve(bg["Y"][i], bg["Y"][k - i])[slice(L, 3 * L + 1)] for i in range(k + 1)) for k in range(Jn)])
        bg["ci"] = inv_series(bg["c"], L)
        self.bg = bg
        self.mo = np.arange(-M, M + 1, 2)
        self.me = np.arange(-(M + 1), M + 2, 2)
        self.no, self.ne = len(self.mo), len(self.me)
        k = np.arange(Jn)
        self.DL = np.diag(k * 1.0) - np.diag((k[1:] - 1) * s, -1)
        self.UP = a * np.tril(s ** (k[:, None] - k[None, :] * 1.0), -1)
        self.DV = np.diag(-2.0 * k) + np.diag(k[1:] / s, 1) + np.diag((k[1:] - 1) * s, -1)
        self._mm = {}

    def mm(self, name, out, inn):
        key = (name, id(out), id(inn))
        if key not in self._mm:
            self._mm[key] = MF.mulmat(self.bg[name], out, inn, self.L, self.s)
        return self._mm[key]

    def kr(self, P, n):
        return np.kron(P, np.eye(n))

    def Dop(self, mu, ell):
        """D on a field of total offset ell: c^-1 (ell + i mu omega + 2 delta), on the set mu"""
        n = len(mu)
        S = np.diag(np.tile(ell + 1j * mu * self.w, self.Jn)) + 2 * self.kr(self.DL, n)
        return self.mm("ci", mu, mu) @ S

    def ds(self, n):
        return 2.0 / self.a * self.kr(self.DV, n)

    def parts(self, lt, scale=1.0):
        """N(lt) on x = (chi, Q): row 1 Q = D chi, row 2 (D D)^-1 of the test field's tau at scale 0 and of rho1 at scale 1"""
        e, e1, a, J, Jn = self.e, self.e1, self.a, self.J, self.Jn
        mo, me, no, ne = self.mo, self.me, self.no, self.ne
        mm, kr = self.mm, self.kr
        n = Jn * no
        Io, Ie = np.eye(n), np.eye(Jn * ne)
        Do = lambda ell: self.Dop(mo, ell)
        dso, dse = self.ds(no), self.ds(ne)
        UPo, UPe = kr(self.UP, no), kr(self.UP, ne)
        Z0 = np.zeros((n, n))
        chi = np.hstack([Io, Z0])
        f0 = np.hstack([Z0, Io])
        f1 = Do(lt + 1) @ f0
        Au = (1 + e) * Io + 2 * e * kr(self.DL, no) + e * mm("uE", mo, mo)
        tau = f1 - Au @ dso @ chi
        DD = Do(lt + 3) @ Do(lt + 2)
        Ya = mm("Y", me, mo)
        Y2e = mm("Y2", me, me)
        A1 = dse - SIGMA * Y2e
        Gm, C0 = A1[:J * ne, ne:], A1[:J * ne, :ne]
        sgn = -1.0 if MUT == "sign" else 1.0
        src = SIGMA * (Ya @ f1 - mm("W", me, mo) @ f0)
        a_rest = sl.solve_triangular(Gm, src[:J * ne], lower=True, check_finite=False)
        a0 = -SIGMA * (Ya @ f0)[:ne] / (lt + 1 + 1j * me * self.w)[:, None]
        a_rest = a_rest - sl.solve_triangular(Gm, C0 @ a0, lower=True, check_finite=False)
        amat = np.vstack([a0, a_rest])
        Ymo = mm("Y", mo, me)
        p = f1 + Ymo @ amat
        Dp = Do(lt + 2) @ p
        ps = dso @ p
        F1 = Ie if "f1" in OFF else Ie + e1 * mm("uE", me, me)
        Lop = Ie if "lop" in OFF else (1 + 2 * e1) * Ie + 2 * e1 * kr(self.DL, ne) - e1 * UPe @ mm("G", me, me)
        Mg = Lop @ dse + F1 @ Y2e
        rhs = F1 @ (Ya @ Dp + (0 if "pz" in OFF else e) * UPe @ mm("Z", me, mo) @ ps)
        gm = sl.solve_triangular(Mg[:J * ne, ne:], rhs[:J * ne], lower=True, check_finite=False)
        g = np.vstack([np.zeros((ne, gm.shape[1]), complex), gm])
        if MUT == "nog":
            g = 0 * g
        eps = dse @ g
        q = Dp - sgn * Ymo @ g
        dW = ps if "dw" in OFF else (1 + e) * ps + 2 * e * kr(self.DL, no) @ ps + e * mm("uE", mo, mo) @ ps
        if MUT != "noeps" and "ze" not in OFF:
            dW = dW + e * UPo @ mm("Z", mo, me) @ eps
        rho1 = Do(lt + 3) @ q - mm("W", mo, me) @ g - dW
        r2 = sl.solve(DD, tau + scale * (sl.solve(DD, rho1) - tau), check_finite=False) if False else tau + scale * (sl.solve(DD, rho1, check_finite=False) - tau)
        N = np.vstack([np.hstack([Do(lt), -Io]), r2])
        return dict(N=N, tau=tau, rho1=rho1, g=g, eps=eps, a=amat, p=p)


def sigma_min(N):
    return sl.svdvals(N, check_finite=False)[-1]


def root_near(rx, lt, scale=1.0, tol=1e-9, it=12, h=1e-5, seed=0, verbose=True):
    """a root of N(lt) = 0 near lt by Ruhe's nonlinear inverse iteration: y = N(l)^-1 N'(l) x, l <- l - x'x / x'y"""
    l0 = complex(lt)
    n = rx.parts(l0, scale)["N"].shape[0]
    x = np.random.default_rng(seed).standard_normal(n) + 0j
    x /= np.linalg.norm(x)
    for k in range(it):
        N0 = rx.parts(l0, scale)["N"]
        d = (rx.parts(l0 + h, scale)["N"] - rx.parts(l0 - h, scale)["N"]) / (2 * h)
        y = sl.lu_solve(sl.lu_factor(N0, check_finite=False), d @ x, check_finite=False)
        step = -np.vdot(x, x) / np.vdot(x, y)
        l0 = l0 + step
        x = y / np.linalg.norm(y)
        if verbose:
            print(f"    iter {k}: lam_test {l0.real:.9f} {l0.imag:+.9f}i  step {abs(step):.2e}", flush=True)
        if abs(step) < tol:
            break
    return l0


def solved_rows(sol, D):
    """the solved steady rate and pair of chain_finite_pairs.csv for the block of the state's D whose known modes are off by least"""
    import csv
    rows = [r for r in csv.DictReader(open(os.path.join(HERE, "chain_finite_pairs.csv"))) if int(r["solution"]) == sol and abs(float(r["D"]) - D) < 1e-9]
    if not rows:
        raise SystemExit(f"no row for solution {sol} D {D}")
    r = min(rows, key=lambda r: float(r["known_modes_off_by"]))
    return float(r["front_Re"]), complex(float(r["L1_Re"]), float(r["L1_Im"])), complex(float(r["L2_Re"]), float(r["L2_Im"]))


def state_path(states, sol, D):
    import glob
    hits = sorted(glob.glob(os.path.join(os.path.expanduser(states), f"s{sol}_D{D}_*.txt")))
    if len(hits) != 1:
        raise SystemExit(f"states of s{sol} D {D}: {hits}")
    return hits[0]


def chain(states, sol, Dstr, J, M, scales, out):
    """the three rates of chain_finite_pairs.csv for one state, found from the solved values (scale 1) and from the test field's (scale 0)"""
    import csv
    path = state_path(states, sol, Dstr)
    front, L1, L2 = solved_rows(sol, float(Dstr))
    rx = RX(path, J, M, D=Dstr)
    guess = {0.0: [0.0, 0.5 * (L1 + L2).real - 2 + 0.7j * (1 - 0.1 * (sol - 2)) + 0.0], 1.0: [front - 2, L1 - 2, L2 - 2]}
    exist = os.path.exists(out)
    f = open(out, "a", newline="")
    wr = csv.writer(f)
    if not exist:
        wr.writerow(["solution", "D", "J", "M", "s", "scale", "mutate", "start_Re", "start_Im", "rate_Re", "rate_Im", "solved_Re", "solved_Im", "diff"])
    for sc in scales:
        for k, st in enumerate(guess[sc]):
            r = root_near(rx, complex(st), scale=sc, verbose=False) + 2
            ref = [front, L1.real, L2.real][k] if sc == 1.0 else float("nan")
            wr.writerow([sol, Dstr, J, M, rx.s, sc, MUT or "", f"{complex(st).real:.6f}", f"{complex(st).imag:.6f}", f"{r.real:.9f}", f"{r.imag:.9f}", f"{ref:.9f}", 0.0, f"{abs(r.real - ref):.2e}" if sc == 1.0 else ""])
            f.flush()
            print(f"solution {sol} D {Dstr} J {J} M {M} scale {sc}: rate {r.real:.9f} {r.imag:+.9f}i  solved {ref:.9f}", flush=True)


def stack_start(sol, D):
    """the first pair of the harmonic stack of the test field (mode_tones_finite_table.csv), as lam_test"""
    import csv
    for r in csv.DictReader(open(os.path.join(HERE, "mode_tones_finite_table.csv"))):
        if int(r["solution"]) == sol and abs(float(r["D"]) - D) < 1e-9:
            m, sq = float(r["mean_stack"]), float(r["sq_stack"])
            return complex(m - 2, np.sqrt(sq) if sq > 0 else 0.0), np.sqrt(abs(sq))
    raise SystemExit(f"no table row for solution {sol} D {D}")


def pair(states, sol, Dstr, J, M, harms, steps, out):
    """the first pair of rates with the background cut to the harmonics |h| <= H, the reaction raised from 0 to 1 in steps; sq = (Im)^2, or minus the squared half difference for a real pair"""
    import csv
    global HARM
    z0, half = stack_start(sol, float(Dstr))
    path = state_path(states, sol, Dstr)
    exist = os.path.exists(out)
    f = open(out, "a", newline="")
    wr = csv.writer(f)
    if not exist:
        wr.writerow(["solution", "D", "J", "M", "s", "harm", "off", "mutate", "scale", "rate_Re", "rate_Im", "partner_Re", "sq"])
    for H in harms:
        HARM = None if H < 0 else H
        rx = RX(path, J, M, D=Dstr)
        z = z0
        for sc in steps:
            z = root_near(rx, z, scale=sc, verbose=False)
            partner = float("nan")
            sq = z.imag ** 2
            if abs(z.imag) < 1e-6:
                cand = [root_near(rx, z.real + d, scale=sc, verbose=False) for d in (0.3, -0.3)]
                cand = [c for c in cand if abs(c - z) > 1e-3 and abs(c.imag) < 1e-6]
                if cand:
                    pz = min(cand, key=lambda c: abs(c - z))
                    partner = pz.real + 2
                    sq = -((z.real - pz.real) / 2) ** 2
            wr.writerow([sol, Dstr, J, M, rx.s, H, ",".join(sorted(OFF - {""})), MUT or "", sc, f"{z.real + 2:.9f}", f"{z.imag:.9f}", f"{partner:.9f}", f"{sq:.6f}"])
            f.flush()
            print(f"solution {sol} D {Dstr} harm {H} scale {sc}: rate {z.real + 2:.7f} {z.imag:+.7f}i partner {partner:.7f} sq {sq:.5f}", flush=True)


A1 = {1: 3.032452, 2: -0.472663, 3: -3.663116, 4: -6.67455}


def slope(states, sol, Dstr, J, M, out):
    """the first-order shift of the steady rate: (rate at scale 1 - rate at scale 0) / e against a1 of proof/FRONT_SLOPE.md"""
    import csv
    path = state_path(states, sol, Dstr)
    rx = RX(path, J, M, D=Dstr)
    e = rx.e
    r1 = root_near(rx, A1[sol] * e, scale=1.0, verbose=False)
    r0 = root_near(rx, 0.0, scale=0.0, verbose=False)
    sl_ = (r1 - r0).real / e
    exist = os.path.exists(out)
    with open(out, "a", newline="") as f:
        wr = csv.writer(f)
        if not exist:
            wr.writerow(["solution", "D", "e", "J", "M", "mutate", "rate1_minus_2", "rate0_minus_2", "shift_over_e", "a1", "diff"])
        wr.writerow([sol, Dstr, f"{e:.6e}", J, M, MUT or "", f"{r1.real:.10f}", f"{r0.real:.10f}", f"{sl_:.6f}", A1[sol], f"{sl_ - A1[sol]:+.2e}"])
    print(f"solution {sol} D {Dstr} e {e:.4e}: rate1-2 {r1.real:.10f}, rate0-2 {r0.real:.10f}, shift/e {sl_:.6f}, a1 {A1[sol]}", flush=True)


def momentum_residual(rx):
    """c^-1 (2 + i mu omega + 2 theta) E - Y Z (1 - e + e u E) on the stored state (the constraint D E = kappa zeta (1 - e + 2 e s E)), relative to the size of both terms, over the powers 0 to 3 (the series are cut at harmonic 34, which spoils the higher ones)"""
    mo, me, e = rx.mo, rx.me, rx.e
    sc = rx.s ** np.arange(rx.Jn)
    vec = lambda name, ms: (rx.bg[name][:, rx.L + ms] * sc[:, None]).reshape(-1)
    Ev, Zv = vec("E", me), vec("Z", mo)
    sign = 1 + e if MUT == "mom" else 1 - e
    yz = rx.mm("Y", me, mo) @ Zv
    rhs = sign * yz + e * rx.mm("uE", me, me) @ yz
    lhs = rx.Dop(me, 2) @ Ev
    keep = (np.arange(rx.Jn) <= 3).repeat(rx.ne)
    return np.linalg.norm((lhs - rhs)[keep]) / np.linalg.norm(rhs[keep])


def check(states):
    """exit 1 when a check fails: the momentum constraint on a stored state, the rate near 0.207 + 1.187i of the D = infinity state with the reaction equal to the test field's (the two equations agree on solutions only, not on arbitrary u), and with --rates the solved steady rate at D 18.058"""
    bad = 0
    J, M = int(KW.get("J", 40)), int(KW.get("M", 33))
    rx = RX(state_path(states, 2, "18.058"), J, M, D="18.058")
    r = momentum_residual(rx)
    ok = r < 1e-6
    bad += not ok
    print(f"  [{'ok' if ok else 'FAIL'}] momentum constraint D E = kappa zeta (1 - e + e u E) on s2 D 18.058: relative residual {r:.2e} (limit 1e-6)")
    inf = RX(os.path.join(os.path.expanduser(states), "..", "states_inf", "n2.txt"), 40, 13, D="inf")
    start = 0.207 + 1.187j
    try:
        z0 = root_near(inf, start, scale=0.0, verbose=False)
        z1 = root_near(inf, z0, scale=1.0, verbose=False)
        d = abs(z1 - z0)
    except Exception:
        d = float("inf")
    ok = d < 1e-5
    bad += not ok
    print(f"  [{'ok' if ok else 'FAIL'}] e = 0 (n2, J 40, M 13): the reaction's rate near {start} equals the test field's: |z1 - z0| = {d:.1e} (limit 1e-5; at M 9, 13, 17, 21 it is 2.8e-4, 1.3e-6, 2.1e-7, 2.1e-7)")
    if "rates" in KW:
        rx = RX(state_path(states, 2, "18.058"), 60, 13, D="18.058")
        z = root_near(rx, 1.5622 - 2, scale=1.0, verbose=False).real + 2
        ok = abs(z - 1.562252) < 1e-3
        bad += not ok
        print(f"  [{'ok' if ok else 'FAIL'}] steady rate of s2 D 18.058 at J 60 M 13: {z:.6f} against solved 1.562252 (limit 1e-3)")
    print("PASS" if not bad else f"{bad} FAILED")
    return 1 if bad else 0


def cross(files, out):
    rows = {}
    for f in files:
        for r in csv.DictReader(open(os.path.expanduser(f))):
            if r["solution"] == "solution" or float(r["scale"]) != 1.0 or float(r["sq"]) > 1.5:
                continue
            rows.setdefault((r["solution"], r["harm"], r["off"], r["mutate"]), {})[float(r["D"])] = float(r["sq"])
    with open(out, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["solution", "harm", "off", "mutate", "n_D", "D_list", "sq_list", "zero_D_linear", "zero_D_quadratic"])
        for (sol, h, off, mu), d in sorted(rows.items()):
            Ds = sorted(d)
            sq = [d[x] for x in Ds]
            lin = quad = ""
            if len(Ds) >= 2:
                c = np.polyfit(Ds[:2], sq[:2], 1)
                lin = f"{-c[1] / c[0]:.4f}"
            if len(Ds) >= 3:
                rt = np.roots(np.polyfit(Ds[:3], sq[:3], 2))
                rt = rt[np.isreal(rt)].real
                if len(rt):
                    quad = f"{rt[np.argmin(abs(rt - Ds[0]))]:.4f}"
            wr.writerow([sol, h, off, mu, len(Ds), " ".join(map(str, Ds)), " ".join(f"{x:.6f}" for x in sq), lin, quad])


def main():
    cmd = ARGS[0] if ARGS else ""
    J, M = int(KW.get("J", 40)), int(KW.get("M", 17))
    if cmd == "chain":
        chain(KW.get("states", "~/Source/out-fintones/states"), int(ARGS[1]), ARGS[2], J, M, [float(v) for v in KW.get("scales", "1").split(",")], KW.get("out", "mode_reaction_rates.csv"))
        return 0
    if cmd == "check":
        return check(KW.get("states", "~/Source/out-fintones/states"))
    if cmd == "pair":
        pair(KW.get("states", "~/Source/out-fintones/states"), int(ARGS[1]), ARGS[2], J, M, [int(v) for v in KW.get("harms", "0").split(",")], [float(v) for v in KW.get("steps", "0,0.5,1").split(",")], KW.get("out", "mode_reaction_pairs.csv"))
        return 0
    if cmd == "cross":
        cross(KW["in"].split(","), KW.get("out", "mode_reaction_cross.csv"))
        return 0
    if cmd == "slope":
        slope(KW.get("states", "~/Source/out-fintones/states"), int(ARGS[1]), ARGS[2], J, M, KW.get("out", "mode_reaction_slope.csv"))
        return 0
    if cmd == "rates":
        rx = RX(ARGS[1], J, M, D=KW.get("D"))
        for lam in KW.get("lam", "").split(","):
            r = root_near(rx, complex(lam) - 2, scale=float(KW.get("scale", 1)))
            print(f"mode rate {r.real + 2:.9f} {r.imag:+.9f}i from {lam}", flush=True)
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
