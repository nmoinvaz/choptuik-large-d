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

  period_scan4.py branch STATE --to H1 [--dh D]                 follow the minimizer from STATE's h to H1
  period_scan4.py run STATE --to H1 --dh D --label s4down --out DIR --csv DIR/branch.csv   the same, one row per step, resumable
  period_scan4.py zero STATE --label s4 --kind zero --csv F     the misfit of the state's own field at its own h
  period_scan4.py blend STATE --other STATE2 --h H --w W --q Q  minimize from a mix of two solutions' fields
  period_scan4.py sweep STATE_DIR --out DIR --dim 4             every branch of the dimension as a job (states s<k>_c20.txt)
  period_scan4.py confirm STATE_DIR --out DIR --grids F1 F2     Newton solves of the period on finer grids from starts moved by +-dh
  period_scan4.py verify CSV --dim 4 [--mutate=period]                          exit 1 if a zero row has mu >= 1e-10 or a period off the known one;
                                                                for a confirm CSV, if the sides, grids or known period disagree
  period_scan4.py selftest STATE --label s1 --out DIR           the clean zero verifies, both controls must not (exit 1 if one does)

The tracked tables are made from the runs' CSVs (the raw-data folder I1326-scan4-dh610/) by
  period_scan4.py collect solver/newmath/period_scan4_d4.csv --csv-in r2/s*/branch.csv r3/zero.csv r4/blend.csv
  period_scan4.py collect solver/newmath/period_scan4_d12.csv --csv-in d12/r1/zero.csv d12/r1/s4down08.csv d12/r2/blend_*.csv d12/r3/s*/branch.csv
  period_scan4.py collect solver/newmath/period_scan4_confirm_d4.csv --csv-in r5/confirm.csv r5/confirm_f2*.csv
(d12/r1/s4down08.csv is d12/r1/s4down/branch.csv, made with --dh 0.08, with its label s4down changed to s4down08 by sed)
and the figures by plot_period_scan4.py --dim 4 and --dim 12.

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


def chord(lin, r, un, ro, Q, S):
    """the same matrices with a new residual r (as the program formed it) and the new squared norm of u"""
    new = Lin.__new__(Lin)
    new.__dict__.update(lin.__dict__)
    new.g = [Q[(j + 1) % S] @ r[ro[j]:ro[j + 1]] for j in range(S)]
    new.rn = sum(np.sum(g ** 2) for g in new.g)
    new.un = un
    new.b = np.zeros(lin.N)
    for j in range(S):
        k = (j + 1) % S
        new.b[lin.off[j]:lin.off[j + 1]] -= lin.B[j].T @ new.g[j]
        new.b[lin.off[k]:lin.off[k + 1]] -= lin.C[j].T @ new.g[j]
    return new


def minimize(srv, h, hist=None, maxit=6, inner=6, rtol=1e-3, lam=1e-3, verbose=False, stop_mu=1e-15):
    """Levenberg-Marquardt at the held half period h, the piece matrices renewed once per outer round and the residual
    followed at each inner step. Returns (mu, rounds, status)."""
    srv.cmd(f"h {h!r}")
    srv.cmd("regrid")
    dirn = srv.dir
    a = parse(srv.cmd(f"jac {dirn}"))
    lin = Lin(dirn)
    S = lin.S
    if hist and len(hist) >= 2 and all(len(u) == lin.N for _, u in hist[-2:]):
        (h0, u0), (h1, u1) = hist[-2:]
        pred = u1 + (u1 - u0) * (h - h1) / (h1 - h0)
        (pred - lin.u).astype("<f8").tofile(f"{dirn}/step.bin")
        t = srv.cmd(f"try {dirn}/step.bin 1.0")
        if t != "fail" and parse(t)["rn2"] < lin.rn:
            srv.cmd("accept")
            a = parse(srv.cmd(f"jac {dirn}"))
            lin = Lin(dirn)
    ro = np.concatenate([[0], np.cumsum([lin.mm[(j + 1) % S] for j in range(S)])])
    mu = a["mu"]
    status = "maxit"
    for rnd in range(1, maxit + 1):
        if mu < stop_mu:
            status = "floor"
            break
        start = lin.rn
        cur = lin
        lin.normal()
        for k in range(inner):
            ok = False
            for _ in range(8):
                x = cur.step(lam)
                x.astype("<f8").tofile(f"{dirn}/step.bin")
                pred = cur.rn - cur.predicted(x)
                t = srv.cmd(f"try {dirn}/step.bin 1.0 {dirn}/rtry.bin")
                if t == "fail":
                    lam *= 10
                    continue
                tr = parse(t)
                act = cur.rn - tr["rn2"]
                if act > 0 and act > 0.1 * pred:
                    srv.cmd("accept")
                    lam = max(lam / 5, 1e-12)
                    ok = True
                    break
                lam *= 4
            if not ok:
                break
            un = cur.un
            cur = chord(cur, np.fromfile(f"{dirn}/rtry.bin"), un, ro, lin.Q, S)
            if act < 1e-2 * cur.rn:
                break
        a = parse(srv.cmd(f"jac {dirn}"))
        lin = Lin(dirn)
        mu = a["mu"]
        drop = (start - lin.rn) / max(start, 1e-300)
        if verbose:
            print(f"    round {rnd} mu {mu:.6e} drop {drop:.2e} lam {lam:.1e}", flush=True)
        if drop < rtol:
            status = "flat"
            break
    if hist is not None:
        hist.append((h, lin.u.copy()))
        del hist[:-2]
    return mu, rnd, status


FIELDS = ["dim", "label", "grid", "pieces", "kind", "h", "period", "mu", "rn2", "rounds", "status", "seconds", "state"]


def set_u(srv, target):
    """move the server's state to `target` (the unknowns as float64), whatever the residual there"""
    srv.cmd("jac " + srv.dir)
    cur = Lin(srv.dir)
    if len(target) != cur.N:
        raise ValueError("the target has another layout")
    (target - cur.u).astype("<f8").tofile(f"{srv.dir}/step.bin")
    if srv.cmd(f"try {srv.dir}/step.bin 1.0") == "fail":
        raise RuntimeError("the target cannot be evolved")
    srv.cmd("accept")


def row(w, **kw):
    return {k: kw.get(k, "") for k in FIELDS} | w


def append(path, r):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as fh:
        wr = csv.DictWriter(fh, FIELDS)
        if new:
            wr.writeheader()
        wr.writerow(r)


def follow(srv, h, hend, dh, base, csvp, statedir, plabel=1.0, verbose=False, hist=None, maxit=4, rtol=2e-2):
    """Minimizers at h, h + dh, ... up to hend. One CSV row and one saved state per h.
    plabel multiplies the period written to the CSV (1 except in the control with a wrong label)."""
    os.makedirs(statedir, exist_ok=True)
    hist = hist if hist is not None else []
    sgn = 1 if hend > h else -1
    k = 0
    while (hend - h) * sgn > 1e-9:
        h = h + sgn * min(dh, abs(hend - h))
        k += 1
        t = time.time()
        mu, rounds, st = minimize(srv, h, hist, maxit=maxit, rtol=rtol, verbose=verbose)
        path = os.path.join(statedir, f"{base['label']}_{base['grid']}_{h:.4f}.txt")
        srv.cmd(f"save {path}")
        lin_rn = parse(srv.cmd("eval"))["rn2"]
        append(csvp, row(dict(h=f"{h:.6f}", period=f"{2 * h * plabel:.6f}", mu=f"{mu:.6e}", rn2=f"{lin_rn:.4e}",
                              rounds=rounds, status=st, seconds=f"{time.time() - t:.0f}", state=path), **base))
        print(f"{base['label']} h {h:.4f} mu {mu:.4e} {st} {time.time() - t:.0f} s", flush=True)
    return hist


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["branch", "run", "zero", "blend", "sweep", "confirm", "verify", "collect", "selftest"])
    ap.add_argument("state", nargs="?")
    ap.add_argument("--to", type=float)
    ap.add_argument("--dh", type=float, default=0.1)
    ap.add_argument("--out", default=".")
    ap.add_argument("--keys", nargs="*", default=[])
    ap.add_argument("--label", default="x")
    ap.add_argument("--grid", default="c20")
    ap.add_argument("--dim", default="4")
    ap.add_argument("--csv")
    ap.add_argument("--h", type=float, help="start the run at this half period (default: the state's)")
    ap.add_argument("--plabel", type=float, default=1.0)
    ap.add_argument("--other", help="blend: the other state")
    ap.add_argument("--w", type=float, nargs="*", default=[0.5])
    ap.add_argument("--q", type=int, nargs="*", default=[0])
    ap.add_argument("--kind", default="branch")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--maxit", type=int, default=6)
    ap.add_argument("--grids", nargs="*", default=["F1", "F2"])
    ap.add_argument("--only", type=int, nargs="*", help="sweep, verify: these solutions only")
    ap.add_argument("--csv-in", nargs="*", default=[])
    ap.add_argument("--floor", type=float, default=1e-10, help="verify: mu below this is a zero")
    ap.add_argument("--ptol", type=float, default=2e-3, help="verify: the zero's period may differ from the solution's by this")
    ap.add_argument("--mutate", help="verify a confirm CSV: period adds 1e-6 to one period, which must fail")
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    if a.cmd == "sweep":
        return sweep(a)
    if a.cmd == "confirm":
        return confirm(a)
    if a.cmd == "selftest":
        return selftest(a)
    if a.cmd == "verify":
        return verify(a)
    if a.cmd == "collect":
        return collect(a)
    if a.cmd == "blend":
        return blend(a)
    srv = Server(a.state, a.keys, a.out)
    h = Lin_h(srv)
    base = dict(dim=a.dim, label=a.label, grid=a.grid, kind=a.kind)
    if a.cmd in ("branch", "run"):
        csvp = a.csv or os.path.join(a.out, "branch.csv")
        hist = [(h, Lin(srv.dir).u.copy())]
        if a.h is not None and abs(a.h - h) > 1e-12:
            mu, rounds, st = minimize(srv, a.h, hist, maxit=4, rtol=2e-2)
            h = a.h
        base["pieces"] = Lin(srv.dir).S
        follow(srv, h, a.to, a.dh, base, csvp, os.path.join(a.out, "states"), a.plabel, a.verbose, hist)
    if a.cmd == "zero":
        t = time.time()
        mu, rounds, st = minimize(srv, h, [], maxit=6, rtol=1e-2, verbose=a.verbose)
        base["pieces"] = Lin(srv.dir).S
        append(a.csv or os.path.join(a.out, "zero.csv"), row(dict(
            h=f"{h:.9f}", period=f"{2 * h * a.plabel:.9f}", mu=f"{mu:.6e}", rounds=rounds, status=st,
            seconds=f"{time.time() - t:.0f}", state=a.state), **base))
        print(f"{a.label} {a.grid} h {h:.9f} mu {mu:.4e} {st}")
    srv.close()


# the known solutions: half periods of the stored states and the ends of the branches run from them (about 0.4 past the
# middle between two neighbors)
SOLUTIONS_D4 = {k: v / 2 for k, v in enumerate([3.445452402227821, 7.6963085225142, 11.324972345442, 15.011519051875,
                                                    18.68816642790, 22.3917254830072], 1)}
SOLUTIONS_D12 = {k: v / 2 for k, v in enumerate([2.389189, 2.902559, 3.396246, 3.881117, 4.361442, 4.839179], 1)}


NICE = ["nice", "-n", "10"] if os.nice(0) < 10 else []


def sweep(a):
    """Every branch of one dimension as a job of its own, a.jobs at a time; a.state is the folder of the states
    s<k>_<grid>.txt."""
    import concurrent.futures as cf
    sol = SOLUTIONS_D4 if a.dim == "4" else SOLUTIONS_D12
    ks = sorted(sol)
    jobs = []
    for i, k in enumerate(ks):
        if a.only and k not in a.only:
            continue
        lo = 0.5 if i == 0 else sol[k] - 0.5 * (sol[k] - sol[ks[i - 1]]) - 0.4
        hi = 12.0 if i == len(ks) - 1 else sol[k] + 0.5 * (sol[ks[i + 1]] - sol[k]) + 0.4
        if a.dim != "4":
            lo = max(lo, 0.5) if i else 0.8
            hi = min(hi, 3.0) if i < len(ks) - 1 else 2.95
        for d, end in (("down", lo), ("up", hi)):
            jobs.append([sys.executable, os.path.abspath(__file__), "run", f"{a.state}/s{k}_{a.grid}.txt", "--to", f"{end}",
                         "--dh", f"{a.dh}", "--label", f"s{k}{d}", "--grid", a.grid, "--dim", a.dim,
                         "--out", f"{a.out}/s{k}{d}", "--csv", f"{a.out}/s{k}{d}/branch.csv", "--kind", "branch"] + (
                ["--keys", *a.keys] if a.keys else []))
    env = dict(os.environ, RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")

    def go(j):
        with open(j[j.index("--out") + 1] + ".log", "w") as lg:
            return subprocess.run(NICE + j, stdout=lg, stderr=subprocess.STDOUT, env=env).returncode

    with cf.ThreadPoolExecutor(a.jobs) as ex:
        print(list(ex.map(go, jobs)))


CONFIRM_FIELDS = ["dim", "label", "grid", "pieces", "dh", "start_period", "period", "drift_per_residual", "iterations",
                  "seconds", "status"]
GRIDS = {"F1": (20, ["n0=20", "nn=24", "nf=18", "k=50"]), "F2": (30, ["n0=24", "nn=28", "nf=22", "k=60"])}


def confirm_one(j):
    """one Newton solve of the period on a finer grid from the state's field with the half period moved by dh"""
    import re
    label, grid, state, dh, out, d = j
    pieces, keys = GRIDS[grid]
    env = dict(os.environ, RAYON_NUM_THREADS="2", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    t = time.time()
    p = subprocess.run([*NICE, BIN, "solve", state, out, f"dh={dh}", f"pieces={pieces}", *keys, "it=30", "tol=1e-13"],
                       capture_output=True, text=True, env=env)
    open(out + ".log", "w").write(p.stdout + p.stderr)
    its = [l for l in p.stdout.split("\n") if l.startswith("  it ")]
    sp = re.search(r"start period (\S+)", p.stdout)
    done = [l for l in p.stdout.split("\n") if l.startswith("SOLVED")]
    drift = ""
    if its:
        w = its[0].split()
        drift = f"{float(w[w.index('dh') + 1]) / float(w[3]):.4e}"
    return dict(dim=d, label=label, grid=grid, pieces=pieces, dh=dh, start_period=sp.group(1) if sp else "",
                period=done[0].split()[4] if done else "", drift_per_residual=drift, iterations=len(its),
                seconds=f"{time.time() - t:.0f}", status="solved" if done and p.returncode == 0 else "failed")


def confirm(a):
    """confirm OUT --state DIR: each solution's period from starts moved by +dh and -dh on the grids F1 and F2 (a.grids).
    drift_per_residual is the first Newton step's change of the half period over the residual it answers."""
    import concurrent.futures as cf
    sol = SOLUTIONS_D4 if a.dim == "4" else SOLUTIONS_D12
    jobs = []
    for k in sorted(sol):
        if a.only and k not in a.only:
            continue
        for g in a.grids:
            for dh in (a.dh, -a.dh):
                tag = f"s{k}_{g}_{'p' if dh > 0 else 'm'}"
                jobs.append((f"s{k}", g, f"{a.state}/s{k}_{a.grid}.txt", f"{dh:g}", f"{a.out}/{tag}.txt", a.dim))
    path = a.csv or os.path.join(a.out, "confirm.csv")
    with cf.ThreadPoolExecutor(a.jobs) as ex:
        for r in ex.map(confirm_one, jobs):
            new = not os.path.exists(path)
            with open(path, "a", newline="") as fh:
                wr = csv.DictWriter(fh, CONFIRM_FIELDS, lineterminator="\n")
                if new:
                    wr.writeheader()
                wr.writerow(r)
            print(r["label"], r["grid"], r["dh"], r["period"], r["drift_per_residual"], r["status"], flush=True)


TRACKED = [f for f in FIELDS if f != "state"]


def collect(a):
    """collect OUT_CSV --csv-in FILE...: the rows of the branch and zero CSVs without their state paths, sorted by kind,
    label and h; the confirm CSVs sorted by dim, label, grid and dh"""
    rows = []
    for path in a.csv_in:
        rows += list(csv.DictReader(open(path)))
    conf = bool(rows) and "drift_per_residual" in rows[0]
    if conf:
        rows.sort(key=lambda r: (r["dim"], r["label"], r["grid"], float(r["dh"])))
    else:
        rows.sort(key=lambda r: (r["kind"], r["label"], r["grid"], float(r["h"])))
    with open(a.state, "w", newline="") as fh:
        wr = csv.DictWriter(fh, CONFIRM_FIELDS if conf else TRACKED, extrasaction="ignore", lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)
    print(f"{len(rows)} rows to {a.state}")


def blend(a):
    """blend STATE --other STATE2 --h H --w W... --q Q...: starts that mix the fields of two solutions, (1 - W) u_j + W u'_(j+Q)
    with the sign of the half period's return past the last piece, then minimized at the half period H. Q shifts the clock of
    the second field by Q pieces of the half period. One row per (W, Q), kind blend, label <label>w<W>q<Q>."""
    for w in a.w:
        for q in a.q:
            srv = Server(a.state, a.keys, a.out)
            t = time.time()
            try:
                h0 = Lin_h(srv)
                srv.cmd(f"blend {a.other} {w} {q}")
                h = a.h if a.h is not None else h0
                mu, rounds, st = minimize(srv, h, [], maxit=a.maxit, rtol=2e-2, verbose=a.verbose)
                path = os.path.join(a.out, f"{a.label}w{w:g}q{q}_{h:.4f}.txt")
                srv.cmd(f"save {path}")
                base = dict(dim=a.dim, label=f"{a.label}w{w:g}q{q}", grid=a.grid, kind="blend", pieces=Lin(srv.dir).S)
                append(a.csv or os.path.join(a.out, "blend.csv"), row(dict(
                    h=f"{h:.6f}", period=f"{2 * h:.6f}", mu=f"{mu:.6e}", rounds=rounds, status=st,
                    seconds=f"{time.time() - t:.0f}", state=path), **base))
                print(f"{base['label']} h {h:.4f} mu {mu:.4e} {st} {time.time() - t:.0f} s", flush=True)
            finally:
                srv.close()


def selftest(a):
    """selftest STATE --out DIR: the zero of the state must verify, and the two controls must not: the source of the field
    equations 1e-3 too large (mutate=field with FLOW_FIELD_EPS=1e-3 moves every zero), and the period written with a wrong
    factor (--plabel 1.01). Exit 0 only when the clean run passes and both controls fail."""
    me = os.path.abspath(__file__)
    k = a.label.lstrip("s")
    want = {"clean": 0, "field": 1, "label": 1}
    got = {}
    for name, extra, env in (("clean", [], {}), ("field", ["--keys", "mutate=field"], {"FLOW_FIELD_EPS": "1e-3"}),
                             ("label", ["--plabel", "1.01"], {})):
        out = os.path.join(a.out, f"selftest_{name}.csv")
        if os.path.exists(out):
            os.replace(out, out + ".old")
        e = dict(os.environ, **env)
        subprocess.run([sys.executable, me, "zero", a.state, "--label", a.label, "--grid", a.grid, "--dim", a.dim,
                        "--kind", "zero", "--out", a.out, "--csv", out] + extra, env=e, check=True, stdout=subprocess.DEVNULL)
        v = subprocess.run([sys.executable, me, "verify", out, "--dim", a.dim, "--floor", str(a.floor), "--ptol", str(a.ptol)],
                           capture_output=True, text=True)
        got[name] = v.returncode
        print(f"{name}: verify exit {v.returncode} (want {want[name]}) {v.stdout.strip().splitlines()[-1]}", flush=True)
    return 0 if got == want else 1


def verify(a):
    """Exit 0 when every row of the zero CSV `a.state` is a zero (mu below a.floor) at the period of its solution."""
    known = SOLUTIONS_D4 if a.dim == "4" else SOLUTIONS_D12
    rows = list(csv.DictReader(open(a.state)))
    if rows and "drift_per_residual" in rows[0]:
        return verify_confirm([r for r in rows if not a.only or int(r["label"].lstrip("s")) in a.only], known, a.mutate)
    bad = 0
    for r in rows:
        k = int(r["label"].lstrip("s"))
        p, mu = float(r["period"]), float(r["mu"])
        ok = mu < a.floor and abs(p - 2 * known[k]) < a.ptol
        bad += not ok
        print(f"{r['label']} {r['grid']} period {p:.6f} known {2 * known[k]:.6f} mu {mu:.3e} {'ok' if ok else 'FAILS'}")
    return 1 if bad else 0


def verify_confirm(rows, known, mutate=None, tol=1e-9, drift_max=100.0):
    """Exit 0 when, on every grid, the solves from both sides of each solution end at one period (to tol), the two grids
    agree (to tol), the period is the solution's (to tol), and the drift per unit residual has opposite signs on the two sides
    and is below drift_max in size. Prints a table."""
    from decimal import Decimal as Dec
    if mutate == "period":
        rows[0]["period"] = str(Dec(rows[0]["period"]) + Dec("1e-6"))
    by = {}
    for r in rows:
        by.setdefault((int(r["label"].lstrip("s")), r["grid"]), []).append(r)
    bad = 0
    print("| solution | grid | period | sides differ by | grids differ by | known period differs by | drift per residual | verdict |")
    print("|---|---|---|---|---|---|---|---|")
    for (k, g), rs in sorted(by.items()):
        ps = [Dec(r["period"]) for r in rs]
        dr = [float(r["drift_per_residual"]) for r in rs]
        side = float(abs(ps[0] - ps[-1]))
        other = [Dec(r["period"]) for r in rows if int(r["label"].lstrip("s")) == k and r["grid"] != g]
        grids = f"{float(abs(ps[0] - other[0])):.1e}" if other else "-"
        kd = float(abs(ps[0] - Dec(repr(2 * known[k]))))
        ok = (len(rs) == 2 and side < tol and kd < tol and dr[0] * dr[1] < 0 and max(map(abs, dr)) < drift_max
              and (not other or float(abs(ps[0] - other[0])) < tol) and all(r["status"] == "solved" for r in rs))
        bad += not ok
        print(f"| {k} | {g} | {float(ps[0]):.13f} | {side:.1e} | {grids} | {kd:.1e} | {dr[0]:+.2f}, {dr[1]:+.2f} | {'ok' if ok else 'FAILS'} |")
    return 1 if bad else 0


def Lin_h(srv):
    srv.cmd("jac " + srv.dir)
    return Lin(srv.dir).h


if __name__ == "__main__":
    sys.exit(main() or 0)
