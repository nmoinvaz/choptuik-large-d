#!/usr/bin/env python3
"""mode_field.py: the spherical modes of an echoing solution at D = infinity as modes of a massless test field on it (#1330).

By proof/A_all_modes_shift.md a spherical mode of rate L is a test-field mode of rate lam = L - 2, except L = 1, 2 (mod i omega).  The test field has no
perturbed metric.  Here it is written in the ladder's own variable v = u/(u + a), so a stored ladder state is the background and no center is made:
d/du = (1 - v)^2/a d/dv, u d/du = v (1 - v) d/dv, and with theta = u d/du, on the odd harmonics mu of phase e^(i mu tau),

    (lam + 2 theta + i mu omega) chi = c Q,      (lam + 2 theta + 1 + i mu omega) Q = 2 c d(chi)/du,      c = exp(1/4 int Y^2 du).

The powers 0..J of v and the harmonics |mu| <= M of chi and Q are kept: (lam - L) x = 0 with N = (J+1)(M+1) unknowns each for chi and Q.  Eliminating Q gives
M(lam) chi = 0, M = (lam - D) C^-1 (lam - A) - Qb of order N, block Hessenberg in the power (C^-1 the inverse of the truncated product by c), det M = +-det(lam - L).

    mode_field.py spectrum STATE --J= --M= --out=DIR [--line=-2.1] [--top=1.05] [--tj=0.7] [--tj_check=0.85] [--procs=1] [--mutate=q|shift]
    mode_field.py spectrum STATE … --start=FORECAST.csv
    mode_field.py walk STATE --J= --M= --out=DIR --list=SPECTRUM.json [--line=] [--pieces=48] [--procs=1] [--mutate=scale|drop]
    mode_field.py check STATE [--mutate=term|row]
    mode_field.py table DIR [--csv=data/mode_field.csv] [--check] [--mutate=mode|count|state2]

STATE is a state of the ladder (M J a, omega, then Y_j and Z_j on the odd harmonics).  spectrum takes the dense eigenvalues of L with Re lam > line and
|Im lam| <= top omega and refines each by Newton on the bordered M(lam), at both radial scalings; it exits 1 unless the three known rates come out at
lam = -2, -1, 0 (rates L = 0, 1, 2), those right of the line, to 1e-3, no root is found twice and none lies near the top side.  The test field also has -2, -1, 0 at Im = +-omega, which are
no spherical modes of dphi (0 is the constant shift of phi, notes/WINDING_MODES.md 3.1); how far those are off is printed, and table needs all three within 1e-3 at both blocks to tell them from spherical ones.  walk is the winding of det M along the rectangle line <= Re <= R, |Im| <= top omega,
R the largest row sum of L plus 1, and exits 1 unless it is a count equal to the number of listed eigenvalues in the rectangle.  A step is taken as in
mode_walk_dd.py; repeat a walk with --pieces=96, since a turn of a whole circle between samples is not seen.  Its mutations: scale turns the phase of the
second scaling, drop takes one eigenvalue from the list.  check compares det M with det(lam - L); its mutation term leaves out a term of M, row one of the bound R.

table writes data/mode_field.csv from DIR/sN/spectrum_*.json and walk_*_summary.json.  DIR/sN/state2/ holds the list of another state of solution N (another
a, J or M) at a block; from solution 8 on it is required, and its spherical rates must be those of the larger block to 1e-3 (mutation state2 moves one):

    python3 solver/inner_conv/mode_field.py table RAW/I1330-mm5 --csv=solver/inner_conv/data/mode_field.csv
"""
import csv
import glob
import hashlib
import io
import json
import multiprocessing as mp
import os
import re
import sys
import time

import numpy as np

from scipy.sparse.linalg import LinearOperator, eigs

import mode_hlu as hlu

HERE = os.path.dirname(os.path.abspath(__file__))
FREE = 3.0          # det M is divided by prod (lam + FREE + 2j + i mu omega)(lam + FREE + 1 + 2j + i mu omega), whose zeros lie left of the line
KNOWN = (-2.0, -1.0, 0.0)


def say(s):
    print(s, flush=True)


class State:
    """the background: the series of c and 1/c in v to the power J, harmonics |mu| <= 2M"""

    def __init__(s, path, J, M):
        data = open(path, "rb").read(); s.sha = hashlib.sha256(data).hexdigest()
        t = data.split(); Ms, Js = int(t[0]), int(t[1]); s.a, s.omega = float(t[2]), float(t[3]); K = (Ms + 1) // 2
        if J > Js or M > Ms:
            raise SystemExit(f"the block ({J}, {M}) is larger than the state ({Js}, {Ms})")
        x = np.array(t[4:], float).reshape(Js + 1, 2, K, 2)
        Yp = x[:, 0, :, 0] + 1j * x[:, 0, :, 1]
        s.J, s.M, H = J, M, 2 * Ms
        Y = np.zeros((J + 1, 2 * H + 1), complex)
        for i in range(K):
            m = 2 * i + 1; Y[:, H + m] = Yp[:J + 1, i]; Y[:, H - m] = np.conj(Yp[:J + 1, i])
        mul = lambda p, q: np.convolve(p, q)[H:3 * H + 1]
        E = [sum(mul(Y[i], Y[k - i]) for i in range(k + 1)) / 2 for k in range(J + 1)]
        c = np.zeros((J + 1, 2 * H + 1), complex); c[0, H] = 1
        for k in range(J):                                # (1 - v)^2 dc/dv = (a/4) c Y^2
            g = s.a * sum(mul(c[i], E[k - i]) for i in range(k + 1)) / 2 + 2 * k * c[k]
            if k > 1: g = g - (k - 1) * c[k - 1]
            c[k + 1] = g / (k + 1)
        s.mu = np.arange(-M, M + 1, 2); s.n = len(s.mu); s.N = (J + 1) * s.n
        idx = H + s.mu[:, None] - s.mu[None, :]
        # s.c[k]: the product by the k-th coefficient on the kept harmonics; s.d the exact inverse of that truncated product, block by block.
        # The last row of each is zero and stands for every negative k
        s.c = np.concatenate([c[:, idx], np.zeros((1, s.n, s.n))])
        s.d = np.zeros_like(s.c); s.d[0] = np.eye(s.n)
        for k in range(1, J + 1):
            s.d[k] = -np.sum(s.c[1:k + 1] @ s.d[k - 1::-1], axis=0)

    def k(s, k):
        return np.where(k < 0, s.J + 1, k)

    def dense(s, tj, mutate=""):
        """L of order 2N, the power j scaled by tj^j"""
        J, n, N = s.J, s.n, s.N
        im = 1j * s.mu * s.omega
        A, C, Q, D = (np.zeros((N, N), complex) for _ in range(4))
        for j in range(J + 1):
            r = slice(j * n, (j + 1) * n)
            A[r, r] = -np.diag(2 * j + im)
            D[r, r] = -np.diag(2 * j + (0 if mutate == "shift" else 1) + im)
            if j:
                p = slice((j - 1) * n, j * n)
                A[r, p] = D[r, p] = 2 * (j - 1) * np.eye(n) / tj
            for i in range(j + 1):
                C[r, i * n:(i + 1) * n] = s.c[j - i] * tj ** (i - j)
            for i in range(1, min(j + 2, J + 1)):
                q = s.c[s.k(j - i + 1)] - 2 * s.c[s.k(j - i)] + s.c[s.k(j - i - 1)] if j - i + 1 <= J else 0
                Q[r, i * n:(i + 1) * n] = (1 if mutate == "q" else 2) * i / s.a * q * tj ** (i - j)
        return np.block([[A, C], [Q, D]])

    def pencil(s, z, tj, mutate=""):
        """M(z) of order N, the power j scaled by tj^j"""
        J, n = s.J, s.n
        im = 1j * s.mu * s.omega
        T = np.zeros((s.N, s.N), complex)
        for j in range(J + 1):
            i = np.arange(min(j + 2, J + 1))
            be = (z + 2 * i[:, None] + im[None, :])[:, None, :]
            drop = 0 if mutate == "term" else 1

            def cinv(row):                              # the blocks (row, i) of C^-1 (z - A)
                return s.d[s.k(row - i)] * be - (drop * 2 * i)[:, None, None] * s.d[s.k(row - i - 1)]

            al = z + 2 * j + (0 if mutate == "shift" else 1) + im
            blk = al[None, :, None] * cinv(j)
            if j:
                blk -= 2 * (j - 1) * cinv(j - 1)
            # the term i = 0 carries the factor i, so the index J + 1 it would ask for is not needed
            q = s.c[s.k(np.minimum(j - i + 1, J))] - 2 * s.c[s.k(j - i)] + s.c[s.k(j - i - 1)]
            blk -= ((1 if mutate == "q" else 2) * i / s.a)[:, None, None] * q
            blk *= (tj ** (i - j))[:, None, None]
            T[j * n:(j + 1) * n, :len(i) * n] = blk.transpose(1, 0, 2).reshape(n, len(i) * n)
        return T

    def logdet(s, z, tj, mutate=""):
        """log det M(z) over the free factors"""
        T = s.pencil(z, tj, mutate).T.copy()
        v = hlu.HessLU(T, s.n).logdet()
        free = z + FREE + 2 * np.arange(s.J + 1)[:, None] + 1j * s.mu[None, :] * s.omega
        return v - np.sum(np.log(free)) - np.sum(np.log(free + 1))

    def newton(s, z, tj, mutate="", steps=12):
        """the root of g(z), [[M, b], [c^T, 0]] [x; g] = [0; 1]; returns z and the size of the last step"""
        rng = np.random.default_rng(1)
        b, c = (rng.standard_normal(s.N) + 1j * rng.standard_normal(s.N) for _ in range(2))
        e = np.zeros(s.N + 1, complex); e[-1] = 1
        last = np.inf
        for _ in range(steps):
            M = s.pencil(z, tj, mutate)
            T = np.zeros((s.N + 1, s.N + 1), complex)
            T[:-1, :-1] = M.T; T[-1, :-1] = b; T[:-1, -1] = c
            del M
            f = hlu.HessLU(T, s.n, 1)
            x, y = f.solve_t(e), f.solve(e)
            dMx = (s.pencil(z + 1, tj, mutate) @ x[:-1] - s.pencil(z - 1, tj, mutate) @ x[:-1]) / 2     # M is quadratic in z
            dz = x[-1] / (y[:-1] @ dMx)
            z = z + dz
            b, c = y[:-1] / np.linalg.norm(y[:-1]) * np.sqrt(s.N), x[:-1] / np.linalg.norm(x[:-1]) * np.sqrt(s.N)
            size = abs(dz)
            if size < 1e-11 or size > last / 4 and size < 1e-7:
                return z, size
            last = size
        return z, size


    def around(s, z, tj, count=8, basis=48, mutate=""):
        """the `count` roots of det M nearest to z, by Arnoldi's method on the inverse of the quadratic pencil shifted to z, from one factorization of M(z)"""
        T = s.pencil(z, tj, mutate)
        up, dn = s.pencil(z + 1, tj, mutate), s.pencil(z - 1, tj, mutate)
        up += dn; up /= 2; dn -= up; dn *= -1; up -= T                       # M(z + t) = T + t dn + t^2 up
        f = hlu.HessLU(T.T.copy(), s.n); del T

        def step(v):
            p, q = v[:s.N], v[s.N:]
            return np.concatenate([-f.solve_t(dn @ p + up @ q), p])
        op = LinearOperator((2 * s.N, 2 * s.N), matvec=step, dtype=complex)
        w = eigs(op, k=count, ncv=basis, which="LM", tol=1e-10, return_eigenvectors=False, v0=np.random.default_rng(1).standard_normal(2 * s.N) + 0j)
        return [complex(v) for v in z + 1 / w]


W = {}


def attach(path, J, M):
    W["S"] = State(path, J, M)


def refine(job):
    z0, tj, tc, mutate = job
    S = W["S"]
    z, dz = S.newton(complex(z0), tj, mutate, 3 if mutate in ("q", "shift") else 12)
    z2, _ = S.newton(z, tc, mutate, 2)
    return z0, z, dz, abs(z2 - z)


def point(job):
    z, tj, tc, mutate = job
    S = W["S"]; t = time.time()
    a = S.logdet(z, tj)
    b = S.logdet(z, tc)
    if mutate == "scale":
        b = b + 0.05j * (z.real + z.imag)
    return z, a, b, time.time() - t


def turn(a, b):
    return float(np.angle(np.exp(1j * (b.imag - a.imag))))


def options(argv):
    arg = [a for a in argv if not a.startswith("--")]
    kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in argv if a.startswith("--"))
    return arg, kw


def told(z0, z, dz, sd):
    say(f"  lam {z.real:+.12f} {z.imag:+.12f}i  L {z.real + 2:+.12f}  step {dz:.1e}  scalings {sd:.1e}  from start {abs(z - z0):.1e}")


def spectrum(path, kw):
    t0 = time.time()
    J, M = int(kw["J"]), int(kw["M"]); tj, tc = float(kw.get("tj", 0.7)), float(kw.get("tj_check", 0.85))
    line, top = float(kw.get("line", -2.1)), float(kw.get("top", 1.05)); mutate = kw.get("mutate", ""); procs = int(kw.get("procs", 1))
    S = State(path, J, M); om = S.omega
    say(f"state {path} ({S.sha[:16]}), block ({J}, {M}), order {2 * S.N}, omega {om!r}")
    if "start" in kw:
        right = row_sum(S, tj) + 1
        ev = gather(S, starts(kw["start"], om, top, line), tj, float(kw.get("reach", 0.7)), mutate)
    else:
        L = S.dense(tj, mutate)
        right = float(np.abs(L).sum(1).max()) + 1
        ev = np.linalg.eigvals(L); del L
    t1 = time.time()
    say(f"{len(ev)} roots near the rates of {kw['start']}" if "start" in kw else f"dense eigenvalues in {t1 - t0:.0f} s")
    near = [z for z in ev if z.real > line - 0.2 and abs(abs(z.imag) - top * om) < 0.02 * om]
    cand = sorted((z for z in ev if z.real > line and abs(z.imag) <= top * om), key=lambda z: (-z.real, -z.imag))
    say(f"{len(cand)} with Re > {line} and |Im| <= {top} omega; {len(near)} near the top side")
    with mp.get_context("spawn").Pool(procs, initializer=attach, initargs=(path, J, M)) as pool:
        got = []
        for g in pool.imap(refine, [(z, tj, tc, mutate) for z in cand]):
            got.append(g); told(*g)
    out = [dict(re=z.real, im=z.imag, dense_re=z0.real, dense_im=z0.imag, newton_step=dz, scalings_differ=sd) for z0, z, dz, sd in got]
    zs = [complex(e["re"], e["im"]) for e in out]
    off = lambda hs: max((min((abs(z - (k + 1j * h * om)) for z in zs), default=np.inf) for k in KNOWN if k > line for h in hs), default=0.0)
    miss, copies = off((0,)), off((-1, 1))
    twice = sum(abs(z - w) < 1e-6 for i, z in enumerate(zs) for w in zs[:i])
    ok = miss < 1e-3 and not twice and not near
    if "start" in kw:
        far = [z for z in zs if z.real <= line or abs(z.imag) > top * om]
        say(f"largest way from a start {max(abs(z - z0) for z0, z, _, _ in got):.1e}, largest last step {max(dz for _, _, dz, _ in got):.1e}; {len(far)} left the window")
        ok = ok and not far and max(dz for _, _, dz, _ in got) < 1e-6
    res = dict(state=os.path.basename(path), state_sha256=S.sha, J=J, M=M, order=2 * S.N, tj=tj, tj_check=tc, line=line, top=top, right=right, omega=om,
               mutate=mutate, known_missed_by=float(miss), copies_missed_by=float(copies), found_twice=int(twice), near_top=len(near), start=os.path.basename(kw.get("start", "")), eigen=out, dense_seconds=t1 - t0, seconds=time.time() - t0, ok=bool(ok))
    os.makedirs(kw["out"], exist_ok=True)
    stem = f"{kw['out']}/spectrum_J{J}_M{M}{('_' + mutate) if mutate else ''}"
    json.dump(res, open(stem + ".json", "w"), indent=1)
    say(f"rates 0, 1, 2 missed by at most {miss:.1e}, the copies at Im +-omega by {copies:.1e}; {twice} found twice; total {time.time() - t0:.0f} s")
    say(("PASS " if ok else "FAIL ") + os.path.basename(stem) + (f" (mutation {mutate})" if mutate else ""))
    return 0 if ok else 1


def gather(S, shifts, tj, reach, mutate=""):
    """the roots within `reach` of the shifts with Im >= 0, one `around` for each shift that no root found before lies within 0.05 of, and their conjugates;
    M is singular at a known rate, so it is factorized 0.01 + 0.01i beside a shift"""
    found = []
    for z in sorted((z for z in shifts if z.imag >= 0), key=lambda z: (-z.real, z.imag)):
        if any(abs(z - w) < 0.05 for w in found):
            continue
        t = time.time()
        new = [w for w in S.around(z + 0.01 + 0.01j, tj, mutate=mutate) if abs(w - z) < reach and not any(abs(w - v) < 1e-4 for v in found)]
        found += new
        say(f"  near L {z.real + 2:.3f} {z.imag:+.3f}i, {time.time() - t:.0f} s: " + ", ".join(f"{w.real + 2:.6f} {w.imag:+.6f}i" for w in new))
    return found + [w.conjugate() for w in found if w.imag > 1e-6 and not any(abs(w.conjugate() - v) < 1e-4 for v in found)]


def starts(file, om, top, line):
    """with --start the dense eigenvalues are not made: the roots are looked for near the rates L of a table (columns rate, swing), at their conjugates, all mod 2 i omega,
    and at the known rates.  Nothing says then that the list is whole: the count of `walk` does"""
    with open(file, newline="") as f:
        zs = [complex(float(r["rate"]) - 2, float(r["swing"])) for r in csv.DictReader(f)]
    out = [complex(k, h * om) for k in KNOWN if k > line for h in (0, -1, 1)]
    for z in zs:
        for w in (z, z.conjugate()):
            out += [v for v in (w + 2j * om * k for k in range(-3, 4)) if abs(v.imag) <= top * om]
    return out


def row_sum(S, tj, mutate=""):
    """the largest row sum of |L|, a power at a time"""
    J, n, im = S.J, S.n, 1j * S.mu * S.omega
    most = 0.0
    for j in range(J + 1):
        diag = 2 * (j - 1) / tj if j and mutate != "row" else 0.0
        i = np.arange(j + 1)
        up = np.abs(S.c[j - i] * (tj ** (i - j))[:, None, None]).sum((0, 2))
        i = np.arange(1, min(j + 2, J + 1))
        q = S.c[S.k(j - i + 1)] - 2 * S.c[S.k(j - i)] + S.c[S.k(j - i - 1)]
        low = np.abs((2 * i / S.a * tj ** (i - j))[:, None, None] * q).sum((0, 2))
        most = max(most, float((np.abs(2 * j + im) + diag + up).max()), float((np.abs(2 * j + 1 + im) + diag + low).max()))
    return most


def walk(path, kw):
    t0 = time.time()
    ref = json.load(open(kw["list"]))
    J, M = int(kw.get("J", ref["J"])), int(kw.get("M", ref["M"])); tj, tc = ref["tj"], ref["tj_check"]
    line, top, right = float(kw.get("line", ref["line"])), ref["top"], ref["right"]; mutate = kw.get("mutate", ""); procs = int(kw.get("procs", 1))
    S = State(path, J, M); om = S.omega
    if ref["state_sha256"] != S.sha or (J, M) != (ref["J"], ref["M"]) or ref["mutate"]:
        raise SystemExit("--list is of another state or block, or of a mutated run")
    if line < ref["line"]:
        raise SystemExit("--line is left of the list's own line")
    pieces = int(kw.get("pieces", 48))
    ytop = top * om
    listed = sum(e["re"] >= line and abs(e["im"]) <= ytop for e in ref["eigen"]) - (mutate == "drop")
    xs = [float(v) for v in line + np.geomspace(right - line, 0.5, pieces)] + [line]
    xs[0] = right
    segments = dict(right=[complex(right, ytop * i / 4) for i in range(5)],
                    top=[complex(x, ytop) for x in xs],
                    left=[complex(line, ytop * i / pieces) for i in range(pieces, -1, -1)])
    head = dict(state_sha256=S.sha, J=J, M=M, tj=tj, tj_check=tc, line=line, right=right, top=top, mutate=mutate)
    os.makedirs(kw["out"], exist_ok=True)
    stem = f"{kw['out']}/walk_J{J}_M{M}_p{pieces}{f'_line{line:g}' if 'line' in kw else ''}{('_' + mutate) if mutate else ''}"
    cache, path_points = {}, stem + ".jsonl"
    if os.path.exists(path_points):
        with open(path_points) as f:
            lines = [json.loads(l) for l in f if l.endswith("\n")]
        if lines and lines[0] != head:
            raise SystemExit(f"{path_points} is of another run; move it away")
        for r in lines[1:]:
            cache[complex(r["re"], r["im"])] = (complex(r["a"], r["b"]), complex(r["a2"], r["b2"]))
    new = not os.path.exists(path_points) or os.path.getsize(path_points) == 0
    f = open(path_points, "a")
    if new:
        f.write(json.dumps(head) + "\n"); f.flush()
    say(f"walk along Re {line} and {right:.6g}, |Im| <= {ytop:.6f}, scalings {tj} and {tc}, {pieces} pieces a side, {procs} processes; {len(cache)} points read")
    todo = {name: list(zip(p, p[1:])) for name, p in segments.items()}
    total = {name: 0.0 for name in segments}; steps = {name: 0 for name in segments}; widest = {name: 0.0 for name in segments}
    seen = {name: set() for name in segments}; unsettled = {}
    done = 0
    with mp.get_context("spawn").Pool(procs, initializer=attach, initargs=(path, J, M)) as pool:
        while any(todo.values()):
            need = {}
            for name, ivs in todo.items():
                for a, b in ivs:
                    for z in (a, b, (a + b) / 2):
                        seen[name].add(z)
                        if z not in cache:
                            need[z] = None
            for z, v, v2, sec in pool.imap_unordered(point, [(z, tj, tc, mutate) for z in need], chunksize=1):
                cache[z] = (v, v2)
                f.write(json.dumps(dict(re=z.real, im=z.imag, a=v.real, b=v.imag, a2=v2.real, b2=v2.imag)) + "\n"); f.flush()
                done += 1
                if done % 100 == 1:
                    say(f"    point {done}: z = {z.real:.6g}{z.imag:+.6g}i, {sec:.2f} s a point, {time.time() - t0:.0f} s in all")
            for name, ivs in todo.items():
                nxt = []
                for a, b in ivs:
                    m = (a + b) / 2; fa, fm, fb = cache[a][0], cache[m][0], cache[b][0]
                    d, d1, d2 = turn(fa, fb), turn(fa, fm), turn(fm, fb)
                    if abs(d) < 0.7 and abs(d1) < 0.7 and abs(d2) < 0.7 and abs(d1 + d2 - d) < 1e-6 and abs((fb - fa).real) < 1.5:
                        total[name] += d; steps[name] += 1; widest[name] = max(widest[name], abs(d1), abs(d2), abs(d))
                    elif abs(b - a) < 1e-4:
                        unsettled[name] = repr(a)
                    else:
                        nxt += [(a, m), (m, b)]
                todo[name] = nxt
    f.close()
    out = dict(head, pieces=pieces, omega=om, order=2 * S.N, listed=listed, segments={})
    noise_all = 0.0
    for name in segments:
        noise = max(abs((cache[z][1] - cache[z][0]).real) + abs(turn(cache[z][0], cache[z][1])) for z in seen[name])
        noise_all = max(noise_all, noise)
        out["segments"][name] = dict(turn=total[name], steps=steps[name], points=len(seen[name]), largest_step=widest[name], scalings_differ=noise,
                                     unsettled=unsettled.get(name))
        say(f"segment {name:5s}: {steps[name]} steps, argument {total[name]:+.6f}, largest step {widest[name]:.3f}, scalings differ by at most {noise:.1e}"
            + (f", UNSETTLED near {unsettled[name]}" if name in unsettled else ""))
    w = sum(total.values()) / np.pi
    counts = bool(not unsettled and noise_all < 0.01 and abs(w - round(w)) < 0.01)
    ok = counts and int(round(w)) == listed
    out.update(winding=float(w), count=int(round(w)), scalings_differ=noise_all, seconds=time.time() - t0, is_count=counts, ok=ok)
    json.dump(out, open(stem + "_summary.json", "w"), indent=1)
    say(f"winding {w:.6f}: {round(w)} eigenvalues in the rectangle, the list holds {listed}" if counts else f"winding {w:.6f}: not a count (the list holds {listed})")
    say(f"total {time.time() - t0:.0f} s")
    say(("PASS " if ok else "FAIL ") + os.path.basename(stem) + (f" (mutation {mutate})" if mutate else ""))
    return 0 if ok else 1


def check(path, kw):
    """det M(z) against det(z - L), the sign apart, on a small block at both scalings"""
    mutate = kw.get("mutate", "")
    S = State(path, 12, 7)
    worst = rows = 0.0
    for tj in (0.7, 1.0):
        L = S.dense(tj)
        rows = max(rows, abs(np.abs(L).sum(1).max() / row_sum(S, tj, mutate) - 1))
        for z in (-2.1 + 0.5j, 0.3 + 4j, 2 + 1j, 7 - 3j):
            s1, l1 = np.linalg.slogdet(z * np.eye(len(L)) - L)
            s2, l2 = np.linalg.slogdet(S.pencil(z, tj, mutate))
            r = s2 / s1 * np.exp(l2 - l1)
            T = S.pencil(z, tj, mutate).T.copy()
            r2 = np.exp(hlu.HessLU(T, S.n).logdet() - l1) / s1
            worst = max(worst, abs(r - 1), abs(r2 - 1))
    say(f"det M(z) / det(z - L) - 1: at most {worst:.1e} over 8 points; largest row sum against the full matrix's: {rows:.1e}")
    ok = worst < 1e-9 and rows < 1e-12
    say(("PASS" if ok else "FAIL") + " check" + (f" (mutation {mutate})" if mutate else ""))
    return 0 if ok else 1


COLUMNS = ["solution", "state_sha256", "J", "M", "order", "role", "rate_re", "rate_im", "change", "scalings_differ", "from_known", "from_second_state"]
COPY = 1e-3


def spherical(res):
    """the list's eigenvalues as spherical rates L = lam + 2, one of each class mod 2 i omega; the copies of 0, 1, 2 at Im omega are the test field's alone"""
    om = res["omega"]
    out, alone = [], []
    for e in sorted(res["eigen"], key=lambda e: (abs(e["im"]), -e["im"])):
        z = complex(e["re"], e["im"])
        if any(abs(z - w - 2j * om * k) < COPY for w, _ in out + alone for k in (-1, 0, 1)):
            continue
        (alone if any(abs(abs(z.imag) - om) < COPY and abs(z.real - k) < COPY for k in KNOWN) else out).append((z, e))
    order = lambda v: (-v[0].real, -v[0].imag)
    return sorted(out, key=order), sorted(alone, key=order)


def known_rates():
    """solutions 1 to 5: the rates with Re >= -0.1 of the largest double-double block of data/modes_by_solution.csv"""
    out = {}
    with open(os.path.join(HERE, "data", "modes_by_solution.csv"), newline="") as f:
        for r in csv.DictReader(f):
            if r["precision"] == "dd" and r["role"] == "above":
                out.setdefault(int(r["solution"]), {}).setdefault(int(r["n"]), []).append(complex(float(r["re"]), float(r["im"])))
    return {s: v[max(v)] for s, v in out.items()}


def tensor(rates):
    """tensor-type waves that grow: the rate L - 2 - l, which is lam - l (proof/A_all_modes_shift.md, section 3)"""
    out = []
    top = max(z.real for z, _ in rates)
    for l in range(2, max(4, int(np.ceil(top)))):
        t = [z - l for z, _ in rates if z.real - l > 0 and z.imag > -COPY]
        n = sum(z.real - l > 0 for z, _ in rates)
        out.append(f"l = {l}: {n}" + (" (" + ", ".join(f"{z.real:.4f}" + (f" +- {z.imag:.4f}i" if z.imag > COPY else "") for z in t) + ")" if t else ""))
    return "; ".join(out)


def table(folder, kw):
    mutate = kw.get("mutate", "")
    path = kw.get("csv", os.path.join(HERE, "data", "mode_field.csv"))
    known = known_rates()
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n"); w.writerow(COLUMNS)
    ok = True
    sols = sorted(int(m[1]) for m in (re.fullmatch(r"s(\d+)", os.path.basename(p)) for p in glob.glob(os.path.join(folder, "s*"))) if m)
    if not sols:
        raise SystemExit(f"no folders sN in {folder}")
    for sol in sols:
        d = os.path.join(folder, f"s{sol}")
        runs = [json.load(open(p)) for p in glob.glob(os.path.join(d, "spectrum_J*_M*.json")) if re.fullmatch(r"spectrum_J\d+_M\d+\.json", os.path.basename(p))]
        runs.sort(key=lambda r: (r["order"], r["J"]))
        big = runs[-1]
        if mutate == "mode" and sol == sols[-1]:
            max(big["eigen"], key=lambda e: e["re"])["re"] += 2e-3
        rates, alone = spherical(big)
        om = big["omega"]
        prev, prev_alone = spherical(runs[-2]) if len(runs) > 1 else ([], [])
        walks = [json.load(open(p)) for p in sorted(glob.glob(os.path.join(d, "walk_J*_summary.json")))]
        walks = [x for x in walks if not x["mutate"] and (x["J"], x["M"], x["state_sha256"]) == (big["J"], big["M"], big["state_sha256"])]
        inside = sum(e["re"] >= big["line"] and abs(e["im"]) <= big["top"] * om for e in big["eigen"]) + (mutate == "count" and sol == sols[-1])
        counted = sorted({x["pieces"] for x in walks if x["is_count"] and x["count"] == inside})
        other = [json.load(open(p)) for p in sorted(glob.glob(os.path.join(d, "state2", "spectrum_J*_M*.json")))]
        other = [r for r in other if (r["J"], r["M"]) == (big["J"], big["M"]) and r["state_sha256"] != big["state_sha256"] and r["ok"]]
        second = spherical(other[0])[0] if other else []
        if mutate == "state2" and sol == sols[-1] and second:
            second[0] = (second[0][0] + 2e-3, second[0][1])
        worst_move = worst_known = worst_second = 0.0
        for role, group in (("spherical", rates), ("test_only", alone)):
            for z, e in group:
                L = z + 2
                move = min((abs(z - v - 2j * om * k) for v, _ in prev for k in (-1, 0, 1)), default=np.inf) if role == "spherical" else None
                far = min(abs(L - v - 2j * om * k) for v in known[sol] for k in (-1, 0, 1)) if role == "spherical" and sol in known else None
                apart = min(abs(z - v - 2j * om * k) for v, _ in second for k in (-1, 0, 1)) if role == "spherical" and second else None
                if apart is not None: worst_second = max(worst_second, apart)
                if move is not None: worst_move = max(worst_move, move)
                if far is not None: worst_known = max(worst_known, far)
                w.writerow([sol, big["state_sha256"][:16], big["J"], big["M"], big["order"], role, f"{L.real:.9f}", f"{L.imag:.9f}",
                            "" if move is None or not np.isfinite(move) else f"{move:.1e}", f"{e['scalings_differ']:.1e}", "" if far is None else f"{far:.1e}",
                            "" if apart is None else f"{apart:.1e}"])
        good = (big["ok"] and runs[-2]["ok"] and counted == [48, 96] and len(alone) == 3 == len(prev_alone) and len(prev) == len(rates) and runs[-2]["J"] < big["J"] and runs[-2]["M"] < big["M"] and worst_move < 1e-3
                and (sol not in known or worst_known < 1e-3 and len(known[sol]) == len(rates))
                and (len(second) == len(rates) and worst_second < 1e-3 if second else sol < 8)) if len(runs) > 1 else False
        ok &= good
        say(f"solution {sol}: blocks {', '.join('(%d,%d)' % (r['J'], r['M']) for r in runs)}; {len(rates)} spherical rates with Re >= {big['line'] + 2:g}, "
            f"{len(rates) - 2} growing; walks that count the list's {inside}: {counted} pieces; largest change {worst_move:.1e}"
            + (f", from the known rates {worst_known:.1e} ({len(known[sol])} known)" if sol in known else "")
            + (f", from a second state {worst_second:.1e}" if second else "") + f": {'a count' if good else 'OPEN'}")
        say(f"    tensor waves that grow, {tensor(rates)}")
    if "check" in kw:
        same = open(path, newline="").read().replace("\r\n", "\n") == buf.getvalue()
        say(f"{path}: {'as made from the runs' if same else 'DIFFERS from the runs'}"); ok &= same
    elif not mutate:
        open(path, "w", newline="\n").write(buf.getvalue()); say(f"wrote {path}")
    say(("PASS" if ok else "FAIL") + " table" + (f" (mutation {mutate})" if mutate else ""))
    return 0 if ok else 1


def main():
    arg, kw = options(sys.argv[1:])
    if len(arg) != 2 or arg[0] not in ("spectrum", "walk", "check", "table"):
        print(__doc__)
        return 2
    return dict(spectrum=spectrum, walk=walk, check=check, table=table)[arg[0]](arg[1], kw)


if __name__ == "__main__":
    sys.exit(main())
