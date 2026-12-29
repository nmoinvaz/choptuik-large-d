#!/usr/bin/env python3
"""mode_reaction.py: the shift map at finite D and the metric's reaction on it (#1326; notes/MODE_REACTION.md).

A test field u on the background (mode_tones_finite.py's equation) gives p = D^2 u + kappa a, and the metric perturbation g follows from the constraint
(mode_finite.py's eps equation, g(0) = 0), with a_s = (kappa^2 a + kappa D f - f D kappa)/2, f = D u and D a = -kappa f / 2 at u = 0.  The linearized wave equation then reads
    rho1(u) = D^2 tau(u) + e R(u),     tau(u) = D^2 u - (1 + e) u_s - 2 e T u_s - e u E u_s,
and the rates of the solution are the roots of rho1, at lam = lam_test + 2.  On the powers of v = u/(u + a) and the odd harmonics |mu| <= M.

    mode_reaction.py rates STATE [--J=40 --M=17 --lam=... --scale=1]  roots of rho1 near each --lam (a list, mode rates), scale x e R
    mode_reaction.py check STATE [--J --M]                            e = 0 equals the test field's operator, the constraint holds, the controls fail; exit 1 when one fails
Controls (--mutate=): sign (the kappa f term of g with the other sign), gauge (a(0) = 0), noeps (drops the eps term of the wave equation), nog (g = 0).
Numerical evidence.  Float64, dense matrices; needs the states of mode_finite.py."""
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
        if MUT == "gauge":
            a0 = 0 * a0
        a_rest = a_rest - sl.solve_triangular(Gm, C0 @ a0, lower=True, check_finite=False)
        amat = np.vstack([a0, a_rest])
        Ymo = mm("Y", mo, me)
        p = f1 + Ymo @ amat
        Dp = Do(lt + 2) @ p
        ps = dso @ p
        F1 = Ie + e1 * mm("uE", me, me)
        Lop = (1 + 2 * e1) * Ie + 2 * e1 * kr(self.DL, ne) - e1 * UPe @ mm("G", me, me)
        Mg = Lop @ dse + F1 @ Y2e
        rhs = F1 @ (Ya @ Dp + e * UPe @ mm("Z", me, mo) @ ps)
        gm = sl.solve_triangular(Mg[:J * ne, ne:], rhs[:J * ne], lower=True, check_finite=False)
        g = np.vstack([np.zeros((ne, gm.shape[1]), complex), gm])
        if MUT == "nog":
            g = 0 * g
        eps = dse @ g
        q = Dp - sgn * Ymo @ g
        dW = (1 + e) * ps + 2 * e * kr(self.DL, no) @ ps + e * mm("uE", mo, mo) @ ps
        if MUT != "noeps":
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
    """the solved steady rate and pair of chain_finite_pairs.csv for the lowest-J block (the first row of the state's D)"""
    import csv
    for r in csv.DictReader(open(os.path.join(HERE, "chain_finite_pairs.csv"))):
        if int(r["solution"]) == sol and abs(float(r["D"]) - D) < 1e-9:
            return float(r["front_Re"]), complex(float(r["L1_Re"]), float(r["L1_Im"])), complex(float(r["L2_Re"]), float(r["L2_Im"]))
    raise SystemExit(f"no row for solution {sol} D {D}")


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


def main():
    cmd = ARGS[0] if ARGS else ""
    J, M = int(KW.get("J", 40)), int(KW.get("M", 17))
    if cmd == "chain":
        chain(KW.get("states", "~/Source/out-fintones/states"), int(ARGS[1]), ARGS[2], J, M, [float(v) for v in KW.get("scales", "1").split(",")], KW.get("out", "mode_reaction_rates.csv"))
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
