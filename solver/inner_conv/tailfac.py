#!/usr/bin/env python3
"""The tail's own factor tau(omega, alpha^2) of notes/LADDER_LAW.md, from solves with omega and the shape held (#1326).

At a held omega and a shape number k with alpha^2 = (1 - k)/(1 + k) the center's series is solved with its harmonics
|m| >= 3 of the power J + 1 at zero.  Its first harmonic g at a power j + 1 <= J + 1 is the tail's part (`late`) times
the tail's own factor tau, times what the linear equations give over the tail's part at the same power.  So

    ln tau(S) = ln[unmixed(g_j) / late_j(k)] - ln[A_z linear_g_j / late_j(z)],

with S the place where power j reads the solution and z a shape with A_z = 1e-3 omega, where the equations are linear,

with no number of any solution.  One solve gives a reading at each power, each at its own S.

    chain OUT W J M A2,A2,... --exe=FILE [--size=75] [--threads=1]
        solves up from small A to each alpha^2 in turn; appends every tenth power's reading to OUT/read_wW_JJ_MM.csv
        and keeps each converged state in OUT/wW_aA2_JJ_MM.txt.gz with its g in OUT/states.csv.  LADDER_NUM and
        LADDER_WORDS choose the solver's words.
    read STATES
        the readings of the kept states once more from OUT/states.csv, with no solve
"""

import csv
import gzip
import os
import shutil
import subprocess
import sys
import time

ARGS = sys.argv[1:]
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in ARGS if a.startswith("--"))
sys.argv = sys.argv[:1]
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402

import ladder_climb as lc  # noqa: E402
import ladder_law as law  # noqa: E402
import ladder_law_tail as tail  # noqa: E402

HEAD = "omega alpha2 k J M a A power S S_over_S0 ln_abs_g re_ln_tau im_ln_tau size_condition".split()
STEP = 10
ZERO = 1e-3  # A / omega of the shape that stands for the linear equations


def shape_k(alpha2):
    return (1 - alpha2) / (1 + alpha2)


def linear_all(w, a, J):
    """Y at every power 0..J+1 for A = 1 in the linear equations (`linear_g` of ladder_law_tail.py, all powers kept)"""
    Y, Z = [1 + 0j], []
    for k in range(J + 1):
        Z.append((1 + 2 * k + 1j * w) * Y[k] - (2 * (k - 1) * Y[k - 1] if k else 0))
        b = (2 + 2 * k + 1j * w) * Z[k] - (2 * (k - 1) * Z[k - 1] if k else 0)
        Y.append((a * b / 2 + 2 * k * Y[k] - ((k - 1) * Y[k - 1] if k else 0)) / (k + 1))
    return np.array(Y)


def readings(w, k, a, Y0_first, g):
    """rows (power, S, S/S0, ln|g|, ln tau) at the powers j + 1 = J + 1, J - 9, ... above e^20 that read S below S0.
    Y0_first is the first harmonic of the powers 0..J, g that of the power J + 1."""
    J = len(Y0_first) - 1
    first = np.r_[Y0_first[:, 0], g]
    js = np.array([j for j in range(J, 40, -STEP) if abs(first[j + 1]) > np.exp(20)])
    S0 = tail.action(k)[1]
    S = tail.late(k, w, a, js, at=True, top=S0)[1]
    ok = S < 0.999 * S0
    js, S = js[ok], S[ok]
    z = law.brentq(lambda k: law.power(k) - ZERO**2 / 2, 1e-4, 0.99999999999)
    own, linear_own = tail.late(k, w, a, js), tail.late(z, w, a, js)
    lin = linear_all(w, a, J)
    out = []
    for i, j in enumerate(js):
        row = np.zeros(Y0_first.shape[1], complex)
        row[:] = Y0_first[j + 1] if j < J else 0
        row[0] = first[j + 1]
        u = tail.unmixed(row, k, w, S[i])
        t = np.log(u) - own[i] - (np.log(ZERO * w * lin[j + 1]) - linear_own[i])
        t = t.real + 1j * ((t.imag + np.pi) % (2 * np.pi) - np.pi)
        out.append((int(j) + 1, float(S[i]), float(S[i] / S0), float(np.log(abs(first[j + 1]))), complex(t)))
    return out


def state_name(out, w, alpha2, J, M):
    return f"{out}/w{w}_a{alpha2}_J{J}_M{M}.txt.gz"


def append(path, head, rows):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as f:
        o = csv.writer(f, lineterminator="\n")
        if new:
            o.writerow(head)
        o.writerows(rows)


def record(out, w, alpha2, J, M, a, Y, g):
    """the readings of one converged state, appended to OUT/read_wW_JJ_MM.csv; returns them"""
    k = shape_k(alpha2)
    rows = readings(w, k, a, Y, g)
    size = tail.conditions(k, w)[1]
    A = abs(Y[0, 0])
    append(
        f"{out}/read_w{w}_J{J}_M{M}.csv",
        HEAD,
        [
            [w, alpha2, f"{k:.8f}", J, M, f"{a:.8f}", f"{A:.8f}", power, f"{s:.6f}", f"{ss:.6f}", f"{lg:.4f}",
             f"{t.real:.6f}", f"{t.imag:.6f}", f"{size:.4f}"]
            for power, s, ss, lg, t in rows
        ],
    )
    return rows


def again(states):
    """the readings of the kept states once more, from OUT/states.csv, with no solve"""
    out = os.path.dirname(states)
    for r in csv.DictReader(open(states)):
        w, alpha2, J, M = float(r["omega"]), float(r["alpha2"]), int(r["J"]), int(r["M"])
        with gzip.open(state_name(out, r["omega"], r["alpha2"], J, M), "rt") as f:
            t = f.read().split()
        x = np.array(t[4:], float).reshape(J + 1, 2, (M + 1) // 2, 2)
        record(out, w, alpha2, J, M, float(t[2]), x[:, 0, :, 0] + 1j * x[:, 0, :, 1], complex(float(r["re_g"]), float(r["im_g"])))


def solve(tmp, M, J, a, w, Y, Z, threads):
    lc.write(f"{tmp}/in", M, J, a, w, Y, Z)
    t = subprocess.run(
        ["nice", "-n", "10", lc.EXE, f"{tmp}/in", f"{tmp}/out", "0", "1", threads, "30", "1e-14"],
        capture_output=True,
        text=True,
        env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
    )
    if t.returncode:
        return None
    g = [complex(*map(float, x.split()[1:])) for x in t.stdout.splitlines() if x.startswith("g ")][-1]
    return *lc.read(f"{tmp}/out")[4:], g


def half_square(Y):
    return float((np.abs(Y[0]) ** 2).sum() / 2)


def chain(out, w, J, M, alpha2s, size, threads):
    os.makedirs(out, exist_ok=True)
    tmp = f"{out}/tmp_w{w}_J{J}_M{M}"
    os.makedirs(tmp, exist_ok=True)
    K = (M + 1) // 2
    k1 = law.brentq(lambda k: law.power(k) - 0.05**2 / 2 / w**2, 1e-4, 0.99999999)
    a = float(np.exp(law.brentq(lambda x: tail.late(k1, w, np.exp(x), J).real - size, -11, 0, xtol=1e-3)))
    Y, Z = np.zeros((J + 1, K), complex), np.zeros((J + 1, K), complex)
    Y[0, 0] = 0.05
    A = 0.05
    if (o := solve(tmp, M, J, a, w, Y, Z, threads)) is None:
        sys.exit("the first solve failed")
    Y, Z, g = o
    table = f"{out}/read_w{w}_J{J}_M{M}.csv"
    for alpha2 in alpha2s:
        start = time.time()
        k = shape_k(alpha2)
        L = law.power(k) * w * w
        step = 1.0 * w / 6
        last = (A, Y, Z)
        while True:
            d = np.sqrt(L * (np.abs(Y[0, 0]) ** 2 / half_square(Y))) - abs(Y[0, 0])
            if abs(d) < 1e-10 * abs(Y[0, 0]):
                break
            new = abs(Y[0, 0]) + float(np.clip(d, -step, step))
            q = new / abs(Y[0, 0])
            if (o := solve(tmp, M, J, a, w, Y * q, Z * q, threads)) is None:
                step /= 2
                if step < 1e-2:
                    sys.exit(f"stopped at A {abs(Y[0, 0]):.4f} on the way to alpha2 {alpha2}")
                continue
            Y, Z, g = o
            print(f"  A {abs(Y[0, 0]):.6f} ln|g| {np.log(abs(g)):.2f}  {time.time() - start:.0f} s", flush=True)
        A = abs(Y[0, 0])
        with open(f"{tmp}/out", "rb") as f, gzip.open(state_name(out, w, alpha2, J, M), "wb", compresslevel=6) as gz:
            shutil.copyfileobj(f, gz)
        append(f"{out}/states.csv" if "states" not in OPT else OPT["states"], "omega alpha2 J M a re_g im_g".split(),
               [[w, alpha2, J, M, repr(a), repr(g.real), repr(g.imag)]])
        rows = record(out, w, alpha2, J, M, a, Y, g)
        t = rows[0][4]
        print(f"alpha2 {alpha2}: power {rows[0][0]} S {rows[0][1]:.4f} ln tau {t.real:.4f} {t.imag:.4f}i  "
              f"({time.time() - start:.0f} s)", flush=True)


if __name__ == "__main__":
    v = [x for x in ARGS if not x.startswith("--")]
    if v[:1] == ["chain"]:
        lc.EXE = os.path.abspath(OPT["exe"])
        chain(v[1], float(v[2]), int(v[3]), int(v[4]), [float(x) for x in v[5].split(",")],
              float(OPT.get("size", 75)), OPT.get("threads", "1"))
    elif v[:1] == ["read"]:
        again(v[1])
    else:
        sys.exit(__doc__)
