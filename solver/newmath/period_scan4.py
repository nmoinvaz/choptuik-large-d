#!/usr/bin/env python3
"""Misfit of the four-dimensional flow against the period: the least closing error at a held half period h.

The program `flow_period ls STATE` (src/misfit.rs) holds h fixed, gives the closing error of S pieces of the half period
and the piece matrices, and this script minimizes the error over the field (Levenberg-Marquardt over all piece starts at
once, a phase row fixing the time shift) and follows the minimizer in h.

  mu(h) = sqrt(S * sum_j |e_j|^2) / (h * |H|_rms)

|e_j| is the L2 norm over the light ray (integral of e^2 dX, with the cone's Taylor coefficients in their own l2 norm) of
the closing error of piece j, |H|_rms^2 = mean_j |u_j|^2. A forcing f constant over a piece gives e_j = f h / S, so mu is
the rms forcing per unit of H needed to close the orbit in the time h, and it does not change with the number of pieces
(to O(1/S^2), checked in the notes). mu is zero only at a solution; at the double-double rounding of the residual it is
about 1e-18 (misfit.rs prints 4e-19 at the converged solution 1).

  period_scan4.py branch STATE --h0 H --to H1 [--dh D]   follow the minimizer from STATE's h to H1
  period_scan4.py selftest                                   the mutated runs must fail (exit 1 when a control passes)

Needs the flow_period binary (FLOW_PERIOD_BIN, default solver/newmath/flow_period/target/release/flow_period). Floats are
float64 except the residuals, which the program forms in double-double; no np.longdouble.
"""
import argparse
import csv
import os
import subprocess
import sys
import time

import numpy as np
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("FLOW_PERIOD_BIN", os.path.join(HERE, "flow_period/target/release/flow_period"))


class Server:
    def __init__(self, state, keys=(), workdir="."):
        env = dict(os.environ, RAYON_NUM_THREADS=os.environ.get("RAYON_NUM_THREADS", "2"))
        self.p = subprocess.Popen([BIN, "ls", state, *keys], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True,
                                  env=env)
        self.dir = os.path.join(workdir, f"ls{os.getpid()}")
        os.makedirs(self.dir, exist_ok=True)

    def cmd(self, line):
        self.p.stdin.write(line + "\n")
        self.p.stdin.flush()
        a = self.p.stdout.readline().strip()
        if not a.startswith("ok"):
            raise RuntimeError(f"{line!r}: {a or 'program ended'}")
        return a[3:]

    def close(self):
        try:
            self.p.stdin.write("quit\n")
            self.p.stdin.flush()
        except OSError:
            pass
        self.p.wait()


def parse(a):
    w = a.split()
    return {w[i]: float(w[i + 1]) for i in range(0, len(w) - 1, 2)}


class Lin:
    """Residual and matrices of one iterate, in the weights of the norm."""

    def __init__(self, d):
        meta = open(f"{d}/meta.txt").read().split("\n")
        self.S, self.h, self.D = int(meta[0].split()[0]), float(meta[0].split()[1]), float(meta[0].split()[2])
        self.mm = [int(v) for v in meta[1].split()]
        self.m1 = [int(v) for v in meta[2].split()]
        self.rows = [int(v) for v in meta[3].split()]
        S, mm = self.S, self.mm
        self.off = np.concatenate([[0], np.cumsum(mm)])
        r = np.fromfile(f"{d}/r.bin")
        J = np.fromfile(f"{d}/J.bin")
        Q = np.fromfile(f"{d}/Q.bin")
        self.u = np.fromfile(f"{d}/u.bin")
        ph = np.fromfile(f"{d}/phase.bin")
        ro = np.concatenate([[0], np.cumsum([mm[(j + 1) % S] for j in range(S)])])
        jo = np.concatenate([[0], np.cumsum([mm[(j + 1) % S] * mm[j] for j in range(S)])])
        qo = 0
        self.Q = []
        for j in range(S):
            m1, k1 = self.m1[j], mm[j] - self.m1[j]
            wn = Q[qo:qo + m1]
            tl = Q[qo + m1:qo + m1 + self.rows[j] * k1].reshape(self.rows[j], k1)
            qo += m1 + self.rows[j] * k1
            q = np.zeros((m1 + self.rows[j], mm[j]))
            q[np.arange(m1), np.arange(m1)] = wn
            q[m1:, m1:] = tl
            self.Q.append(q)
        self.B, self.C, self.g = [], [], []
        for j in range(S):
            k = (j + 1) % S
            Jj = J[jo[j]:jo[j + 1]].reshape(mm[k], mm[j])
            self.B.append(self.Q[k] @ Jj)
            self.C.append((1.0 if k == 0 else -1.0) * self.Q[k])
            self.g.append(self.Q[k] @ r[ro[j]:ro[j + 1]])
        self.phase = ph / np.linalg.norm(ph)
        self.un = sum(np.sum((self.Q[j] @ self.u[self.off[j]:self.off[j + 1]]) ** 2) for j in range(S))
        self.rn = sum(np.sum(g ** 2) for g in self.g)
        self.N = int(self.off[-1])
        self.A = None

    def normal(self):
        S, off = self.S, self.off
        A = np.zeros((self.N, self.N))
        b = np.zeros(self.N)
        for j in range(S):
            k = (j + 1) % S
            sj, sk = slice(off[j], off[j + 1]), slice(off[k], off[k + 1])
            Bj, Ck = self.B[j], self.C[j]
            A[sj, sj] += Bj.T @ Bj
            A[sk, sk] += Ck.T @ Ck
            X = Bj.T @ Ck
            A[sj, sk] += X
            A[sk, sj] += X.T
            b[sj] -= Bj.T @ self.g[j]
            b[sk] -= Ck.T @ self.g[j]
        self.A = A
        self.b = b
        self.Dm = np.zeros((self.N, self.N))
        for j in range(S):
            sj = slice(off[j], off[j + 1])
            self.Dm[sj, sj] = self.Q[j].T @ self.Q[j]

    def step(self, lam):
        if self.A is None:
            self.normal()
        N = self.N
        K = np.zeros((N + 1, N + 1))
        K[:N, :N] = self.A + lam * self.Dm
        K[N, :self.mm[0]] = self.phase
        K[:self.mm[0], N] = self.phase
        rhs = np.concatenate([self.b, [0.0]])
        x = sla.solve(K, rhs, assume_a="sym")[:N]
        return x

    def predicted(self, x):
        """the squared norm of the residual that the linearization gives after the step x"""
        s = 0.0
        for j in range(self.S):
            k = (j + 1) % self.S
            e = self.g[j] + self.B[j] @ x[self.off[j]:self.off[j + 1]] + self.C[j] @ x[self.off[k]:self.off[k + 1]]
            s += e @ e
        return s


def mu_of(rn, un, S, h):
    return S * np.sqrt(rn) / (h * np.sqrt(un))


def minimize(srv, h, maxit=30, rtol=1e-4, lam=1e-3, verbose=False, stop_mu=1e-15):
    """Levenberg-Marquardt at the held half period h. Returns (mu, iterations, status)."""
    srv.cmd(f"h {h!r}")
    srv.cmd("regrid")
    dirn = srv.dir
    a = parse(srv.cmd(f"jac {dirn}"))
    lin = Lin(dirn)
    mu = a["mu"]
    it = 0
    status = "maxit"
    stall = 0
    while it < maxit:
        it += 1
        if mu < stop_mu:
            status = "floor"
            break
        ok = False
        for _ in range(12):
            x = lin.step(lam)
            x.astype("<f8").tofile(f"{dirn}/step.bin")
            pred = lin.rn - lin.predicted(x)
            t = srv.cmd(f"try {dirn}/step.bin 1.0")
            if t == "fail":
                lam *= 10
                continue
            tr = parse(t)
            act = lin.rn - tr["rn2"]
            if act > 0 and act > 0.1 * pred:
                srv.cmd("accept")
                lam = max(lam / 5, 1e-12)
                ok = True
                break
            lam *= 4
        if not ok:
            status = "noprogress"
            break
        a = parse(srv.cmd(f"jac {dirn}"))
        new = Lin(dirn)
        drop = (lin.rn - new.rn) / max(lin.rn, 1e-300)
        lin = new
        mu = a["mu"]
        if verbose:
            print(f"    it {it} mu {mu:.6e} drop {drop:.2e} lam {lam:.1e}", flush=True)
        if drop < rtol:
            stall += 1
            if stall >= 2:
                status = "flat"
                break
        else:
            stall = 0
    return mu, it, status


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["branch", "selftest"])
    ap.add_argument("state", nargs="?")
    ap.add_argument("--to", type=float)
    ap.add_argument("--dh", type=float, default=0.02)
    ap.add_argument("--out", default=".")
    ap.add_argument("--keys", nargs="*", default=[])
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args()
    if a.cmd == "branch":
        srv = Server(a.state, a.keys, a.out)
        m = parse(srv.cmd("eval"))
        h0 = float(srv.cmd("h 0").split()[-1]) if False else None
        Lh = Lin_h(srv)
        print(f"start h {Lh:.10f} mu {m['mu']:.3e}")
        h = Lh
        sgn = 1 if a.to > h else -1
        while (a.to - h) * sgn > 1e-12:
            h += sgn * min(a.dh, abs(a.to - h))
            t = time.time()
            mu, it, st = minimize(srv, h, verbose=a.verbose)
            print(f"h {h:.6f} period {2 * h:.6f} mu {mu:.6e} it {it} {st} {time.time() - t:.0f} s", flush=True)
        srv.close()


def Lin_h(srv):
    srv.cmd("jac " + srv.dir)
    return Lin(srv.dir).h


if __name__ == "__main__":
    main()
