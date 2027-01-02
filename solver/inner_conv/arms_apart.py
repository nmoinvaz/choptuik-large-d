#!/usr/bin/env python3
"""The two parts of the misfit apart at one echoing solution of D = infinity, from one tangent of the held problem (#1326).

Near u = 0 the center's solution has two exponentially small parts: the source from the zigzag at S = -S0, and the tail from
S = infinity with its own factor tau.  With l, n the two conditions of ladder_law_tail.conditions (size, and phase / 2),
g = tail * (tau + K e^(l + 2 pi i n) ...) and at a solution g = 0, so the derivative of g in l is the source part itself,
-tau in size, and the derivative in n is 2 pi i times it.  One tangent at the stored state gives both: `ladder` with
LADDER_TANGENT=1 prints the first harmonic of Y_(J+1) and the change of L for a unit change of A and of omega, with every
harmonic |m| >= 3 of Y_(J+1) held at 0 by the higher harmonics of Y_0.  The two conditions of the center at (k, omega) turn
those into g_l and g_n.  Each is divided by the tail's own growth to order J (`ladder_law_tail.late`, no free number) after the
swing of the field's exponent is taken out (`unmixed`); the part that turns with e^(2 pi i n) is the source, the conjugate one
(backward) is a control that stays small.

    arms_apart.py N STATE [--exe=FILE] [--log=FILE] [--threads=1] [--write] [--slope=1.54] [--slope_tau=0] [--wterms=TABLE]
        one solution N from its state file: runs the tangent (or reads --log) and prints and, with --write, updates its
        row in data/ladder_arms_apart.csv.  --wterms=ladder_arms_zero.csv takes the slow terms from the dependence of K and
        tau on omega (d ln K/d omega from its fit in 1/omega^2, d ln tau/d omega from the neighbouring solutions of the table)
        times d omega/d l and d omega/d n of the conditions, in place of --slope times d ell
    arms_apart.py rate
        the angles of tau and K of data/ladder_arms_zero.csv per unit omega between neighbouring solutions
    arms_apart.py shift
        the tail factor's angle, tangent minus apart, at solutions 8 to 28 against omega, ln(k/k8), ln omega, ell and k
    arms_apart.py plainline
        the stored solves' value at each solution against the plain line in alpha^2 through the nearest two, three and four tail rows
    arms_apart.py wcompare
        the readings with the omega terms against those with --slope times d ell (data/ladder_arms_slope_terms.csv, made by
        the same command without --wterms and with --csv=ladder_arms_slope_terms.csv)
    arms_apart.py again N [--mutate=noA]
        the readings of solution N at two or more J or M, less their mode factor A, agree within 0.03 in ln and 0.01 turns;
        exit 1 when not
    arms_apart.py flat [--mutate=noA|halfA]
        the reading less A is one number over J at solutions 8 and 16, and the stored solves meet the tangent at S/S0 = 0;
        exit 1 when not
    arms_apart.py apartin --out=CSV
        the stored single tail solves of ladder_law_parts.csv as a readings file for sqrtlaw.py mode (J = 0)
    arms_apart.py amode --mode=CSV [--apart=CSV]
        data/ladder_arms_a.csv: the mode factor A of each reading, from the CSV of sqrtlaw.py mode (--apart: the same for
        the stored solves, rows with J = 0)
    arms_apart.py zero [--slope=0.9055] [--law=A] [--write]
        ln|tau| of the apart columns and of the tangent readings taken to S/S0 = 0, and the single tail solves corrected
    arms_apart.py reach STATE --Js=90,120,...
        S/S0 at each top power J for the state's shape
    arms_apart.py agree N STATE1 STATE2 [--log1=FILE --log2=FILE] [--tol_ln=0.03 --tol_turns=0.01]
        two states of one solution (two M or two J at one S/S0) read and compared; exit 1 when they differ by more
    arms_apart.py kfit [--slope=0.9055] [--lo=8 --hi=1000]
        ln|K| at S/S0 = 0 against ell, ln omega and omega, a line over the solutions lo..hi
    arms_apart.py law N
        the readings of one solution at several J against powers of S/S0, and S/S0 against J
arms_apart.py N STATE --digits=1e-20 [--exe=FILE]
        the same tangent at a state with every number moved by up to that much: the digits the tangent loses
    arms_apart.py N STATE --mutate=backward|power|swing ...
        each must end differently: the backward part for the source, a wrong power in the tail's growth, the swing left in
    arms_apart.py check --state=FILE
        a planted source and tail through the same reading, and each mutation of it; exit 1 when a control does not fail

The slow terms: K and tau depend on l and n through ell = ln(2 omega / artanh k) only slowly, ln K about --slope times ell.
That is in (l, n) as d ln K = slope d ell, taken into the reading: g_l = -tau (1 + d ln K/dl - d ln tau/dl), g_n = -tau
(2 pi i + d ln K/dn - d ln tau/dn).  The quoted numbers are the mean of the two readings; their difference is `spread_ln`.
"""

import csv
import math
import os
import re
import subprocess
import sys
import tempfile
import time

ARGS = sys.argv[1:]
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in ARGS if a.startswith("--"))
sys.argv = sys.argv[:1]
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
from mpmath import mp  # noqa: E402

import ladder_law as law  # noqa: E402
import ladder_law_tail as tail  # noqa: E402

CSV = f"{HERE}/data/{OPT.get('csv', 'ladder_arms_apart.csv')}"
HEAD = (
    "solution omega l alpha2 M J S_over_S0 S_over_S0_last powers size_condition ln_factor turns_of_factor ln_K turns_of_K "
    "power_std_ln power_std_turns spread_ln spread_turns backward_over_forward ln_factor_l turns_l ln_factor_n turns_n "
    "slope_K omega_terms seconds"
).split()
mutate = OPT.get("mutate", "")
if mutate in ("power", "swing", "noswing"):
    tail.OPT["mutate"] = mutate
EXE = os.path.abspath(OPT["exe"]) if "exe" in OPT else os.path.join(HERE, "ladder", "target", "release", "ladder")
turn = lambda x: (x + 0.5) % 1 - 0.5


def read_state(path):
    """M, J, a, omega and the harmonics of Y_0 as float64, from the head of the file"""
    with open(path) as f:
        M, J, a = f.readline().split()[:3]
        K = (int(M) + 1) // 2
        x = [f.readline() for _ in range(1 + 2 * K)]
    return int(M), int(J), float(a), float(x[0]), np.array([float(t) for t in x[1:]]).reshape(K, 2)


def tangent(state, log=None, threads=1):
    """[(g_A, g_w, dL_A, dL_w)] as (ln of the common size, complex g_A, g_w, dL), from a run of the solver or its log"""
    if log:
        text = open(log).read()
    else:
        env = {**os.environ, "LADDER_TANGENT": "1", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}
        run = ["nice", "-n", "10", EXE, state, os.devnull, "0", "1", str(threads)]
        r = subprocess.run(run, capture_output=True, text=True, env=env)
        if r.returncode:
            sys.exit(f"the tangent failed with exit {r.returncode}: {r.stdout[-400:]}")
        text = r.stdout
    t = {m.group(1): m.groups()[1:] for m in re.finditer(r"^tangent (\w+) (\S+) (\S+) (\S+)", text, re.M)}
    if set(t) != {"A", "omega"}:
        sys.exit("no tangent in the output")
    mp.dps = 60
    g = {k: (mp.mpf(v[0]) + 1j * mp.mpf(v[1]), float(mp.mpf(v[2]))) for k, v in t.items()}
    size = max(abs(g["A"][0]), abs(g["omega"][0]))
    z = lambda k: complex(g[k][0] / size)
    rows = {"A": {}, "omega": {}}
    for m in re.finditer(r"^row (\w+) (\d+) (.*)$", text, re.M):
        x = np.array(m.group(3).split(), float).reshape(-1, 2)
        rows[m.group(1)][int(m.group(2))] = (x[:, 0] + 1j * x[:, 1]) / float(size)
    return float(mp.log(size)), z("A"), z("omega"), g["A"][1], g["omega"][1], rows


def shape(Y0, w):
    L = float((Y0**2).sum() / 2)
    return law.brentq(lambda k: law.power(k) - L / w**2, 1e-4, 0.99999), L


def jacobian(k, w, L, dL):
    """d(l, n, ell)/d(A, omega) for the tangent's changes dL = (dL_A, dL_w): the conditions of the center at (k, omega)"""
    d = lambda f, x, h: (f(x + h) - f(x - h)) / 2 / h
    hk, hw = 1e-3 * k, 1e-3 * w
    cond = lambda k, w: np.array(tail.conditions(k, w)) * [0.5, 1.0]  # n, l
    ck = np.array([d(lambda x: cond(x, w)[i], k, hk) for i in (0, 1)])
    cw = np.array([d(lambda x: cond(k, x)[i], w, hw) for i in (0, 1)])
    ell = lambda k, w: np.log(2 * w / np.arctanh(k))
    ek, ew = d(lambda x: ell(x, w), k, hk), d(lambda x: ell(k, x), w, hw)
    dp = d(law.power, k, hk)
    dk = [dL[0] / w**2 / dp, (dL[1] / w**2 - 2 * L / w**3) / dp]
    # rows l, n, ell; columns A, omega
    J = np.array(
        [
            [ck[1] * dk[0], ck[1] * dk[1] + cw[1]],
            [ck[0] * dk[0], ck[0] * dk[1] + cw[0]],
            [ek * dk[0], ek * dk[1] + ew],
        ]
    )
    return J


def wslopes(table, w):
    """d ln K / d omega and d ln tau / d omega (complex: ln|tau| + 2 pi i turns) at omega w, from the zero table.  K: the fit
    ln|K| = 2 ln omega + c - s / omega^2 over all its solutions.  tau: the parabola through the three solutions nearest w"""
    z = sorted(((float(r["omega"]), float(r["ln_tau_0"]), float(r["turns_tau"]), float(r["ln_K_0"])) for r in rows_of(table)))
    om = np.array([r[0] for r in z])
    s, _, _ = line(om**-2, np.array([r[3] for r in z]) - 2 * np.log(om))
    dK = 2 / w - 2 * s / w**3
    i = int(np.clip(np.argmin(abs(om - w)), 1, len(om) - 2))
    x = om[i - 1 : i + 2]
    d = lambda y: np.polyval(np.polyder(np.polyfit(x, y, 2)), w)
    return dK, d([r[1] for r in z[i - 1 : i + 2]]) + 2j * np.pi * d([r[2] for r in z[i - 1 : i + 2]])


def split(k, w, a, js, Yl, Yn, dell, slope=1.54, slope_tau=0.0, angle=0.0, slow=None):
    """the forward and the backward part of the first harmonics Yl, Yn (rows at the powers js, derivatives in l and in n
    of the misfit): each after the swing is taken out, divided by e^(2 pi i) for n and by the slow terms, as the source
    -tau; with the tail's own growth lt and the S of each power"""
    S0 = tail.action(k)[1]
    lt, S = tail.late(k, w, a, js, at=True, top=3 * S0)
    ul = np.array([tail.unmixed(y, k, w, x) for y, x in zip(Yl, S)])
    un = np.array([tail.unmixed(y, k, w, x) for y, x in zip(Yn, S)])
    dK = (slope - slope_tau) * dell + 2j * np.pi * angle * dell if slow is None else slow * (-1 if mutate == "wsign" else 1)
    Sl, Sn = ul / (1 + dK[0]), un / (2j * np.pi + dK[1])
    fw, bw = (Sl + Sn) / 2, (Sl - Sn) / 2
    if mutate == "backward":
        fw, bw = bw, fw
    return fw, bw, lt, S


def reading(n, state, log=None, threads=1, slope=1.54, slope_tau=0.0, angle=0.0, floor=5.0, powers=1, wterms=None):
    """the row of ladder_arms_apart.csv for one solution: the tangent's rows Y_(j+1) at the powers j = J, J - 5, ... that
    are above e^20, each read at its own S and averaged as ladder_law_tail.parts does"""
    start = time.time()
    M, J, a, w, Y0 = read_state(state)
    K = len(Y0)
    k, L = shape(Y0, w)
    lnS, gA, gw, dLA, dLw, rows = tangent(state, log, threads)
    Jc = jacobian(k, w, L, (dLA, dLw))
    inv = np.linalg.inv(Jc[:2])
    dell = Jc[2] @ inv  # d ell / d l, d ell / d n
    B, S0 = tail.action(k)[:2]
    pad = lambda x: np.r_[x, np.zeros(K - len(x))]
    Y = {c: {J + 1: pad([g])} | rows[name] for c, (name, g) in enumerate((("A", gA), ("omega", gw)))}
    js = np.array([j for j in range(J, J - 200, -5) if j > 0 and j + 1 in Y[0]])
    Y = [np.array([Y[c][j + 1] for j in js]) for c in (0, 1)]
    big = np.log(np.abs(Y[0][:, 0])) + lnS > floor
    js, Y = js[big][:powers], [y[big][:powers] for y in Y]
    Yl, Yn = (Y[0] * inv[0, c] + Y[1] * inv[1, c] for c in (0, 1))
    slow = None
    if wterms:
        dK, dT = wslopes(wterms, w)
        slow = (dK - dT) * inv[1]
        print(f"solution {n}: d omega/d(l, n) {inv[1, 0]:+.4f} {inv[1, 1]:+.4f}, d ln K/d omega {dK:.4f}, d ln tau/d omega "
              f"{dT.real:+.3f}{dT.imag:+.3f}i, slow terms {slow[0]:.4f} {slow[1]:.4f}")
    fw, bw, lt, S = split(k, w, a, js, Yl, Yn, dell, slope, slope_tau, angle, slow)
    def mean(x):
        z = np.log(-x * np.exp(lnS)) - lt
        t = np.unwrap(z.imag) / 2 / np.pi
        return z.real.mean(), turn(t.mean()), z.real.std(), t.std()

    Sl, Sn = fw + bw, fw - bw
    (lnf, tf, sd, st), (lnl, tl, _, _), (lnn, tn, _, _) = mean(fw), mean(Sl), mean(Sn)
    if "verbose" in OPT:
        for j, s_, x, y in zip(js, S, -fw * np.exp(lnS) / np.exp(lt), -bw * np.exp(lnS) / np.exp(lt)):
            print(f"  power {j + 1} S/S0 {s_ / S0:.3f} ln|tau| {np.log(abs(x)):.4f} turns {np.angle(x) / 2 / np.pi:.4f} "
                  f"|bw/fw| {abs(y / x):.3f}")
    c = tail.conditions(k, w)
    size, ph = c[1], tail.turns_over_tail(k, w)
    return dict(
        solution=n,
        omega=w,
        l=tail.ell(k, w),
        alpha2=(1 - k) / (1 + k),
        M=M,
        J=J,
        S_over_S0=float(S[0] / S0),
        S_over_S0_last=float(S[-1] / S0),
        powers=len(js),
        size_condition=size,
        ln_factor=lnf,
        turns_of_factor=tf,
        ln_K=lnf - size,
        turns_of_K=turn(tf + 0.5 - ph),
        power_std_ln=sd,
        power_std_turns=st,
        spread_ln=abs(lnl - lnn),
        spread_turns=abs(turn(tl - tn)),
        backward_over_forward=float(np.mean(abs(bw) / abs(fw))),
        ln_factor_l=lnl,
        turns_l=tl,
        ln_factor_n=lnn,
        turns_n=tn,
        slope_K=0.0 if wterms else slope,
        omega_terms=int(bool(wterms)),
        seconds=time.time() - start,
    )


def write(r):
    rows = [x for x in csv.DictReader(open(CSV))] if os.path.exists(CSV) else []
    fmt = lambda v: f"{v:.6f}" if isinstance(v, float) else str(v)
    new = {k: fmt(r[k]) for k in HEAD}
    rows = [x for x in rows if (x["solution"], x["M"], x["J"]) != (new["solution"], new["M"], new["J"])] + [new]
    rows.sort(key=lambda x: (int(x["solution"]), int(x["J"]), int(x["M"])))
    with open(CSV, "w", newline="") as f:
        o = csv.DictWriter(f, HEAD, lineterminator="\n")
        o.writeheader()
        o.writerows(rows)


def planted():
    """the reduction from the tangent's rows to tau on a planted source and tail: rows made from a known tau by the inverse
    of `unmixed` under the unmutated equations, then read as asked by --mutate; returns the error in ln|tau| and in turns"""
    M, J, a, w, Y0 = read_state(OPT["state"])
    k, _ = shape(Y0, w)
    held = tail.OPT.pop("mutate", None)
    js = np.array([J])
    lt, S = tail.late(k, w, a, js, at=True, top=3 * tail.action(k)[1])
    dell = np.array([0.037, 0.108])
    slope = 1.54
    dK = slope * dell
    tau = np.exp(-3.5 + 2j * np.pi * 0.13)
    fw = -tau * np.exp(lt)
    bw = 0.3 * np.exp(0.4j) * fw
    target = [(fw + bw) * (1 + dK[0]), (fw - bw) * (2j * np.pi + dK[1])]
    size = 3 * np.arange(1)
    unit = np.array([[tail.unmixed(np.array([v]), k, w, S[0]) for v in (1, 1j)]])[0]
    A = np.array([[unit[0].real, unit[1].real], [unit[0].imag, unit[1].imag]])
    rows = []
    for t in target:
        x = np.linalg.solve(A, [t[0].real, t[0].imag])
        rows.append(np.array([[x[0] + 1j * x[1]]]))
    if held:
        tail.OPT["mutate"] = held
    fw2, _, lt2, _ = split(k, w, a, js, rows[0], rows[1], dell, slope)
    back = np.log(-fw2) - lt2
    err = abs(back.real[0] - np.log(abs(tau))), abs(turn(back.imag[0] / 2 / np.pi - 0.13))
    slow = np.array([-0.05 + 0.02j, 0.09 - 0.03j])
    target = [(fw + bw) * (1 + slow[0]), (fw - bw) * (2j * np.pi + slow[1])]
    rows = []
    for t in target:
        x = np.linalg.solve(A, [t[0].real, t[0].imag])
        rows.append(np.array([[x[0] + 1j * x[1]]]))
    fw2, _, lt2, _ = split(k, w, a, js, rows[0], rows[1], dell, slope, slow=slow)
    back = np.log(-fw2) - lt2
    return max(err[0], abs(back.real[0] - np.log(abs(tau)))), max(err[1], abs(turn(back.imag[0] / 2 / np.pi - 0.13)))


def digits(n, state, eps, threads=1):
    """the same reading at a state with every number moved by up to eps (relative): what the tangent does to the digits"""
    rng = np.random.default_rng(1)
    mp.dps = 90
    lines = open(state).read().split("\n")
    out = lines[:2] + [mp.nstr(mp.mpf(v) * (1 + mp.mpf(eps) * float(rng.uniform(-1, 1))), 85, min_fixed=1, max_fixed=0) for v in lines[2:] if v]
    path = tempfile.mktemp(suffix=".txt", dir=OPT.get("tmp", tempfile.gettempdir()))
    open(path, "w").write("\n".join(out) + "\n")
    r0 = reading(n, state, OPT.get("log"), threads)
    r1 = reading(n, path, None, threads)
    os.replace(path, path + ".done")
    d = abs(r1["ln_factor"] - r0["ln_factor"])
    t = abs(turn(r1["turns_of_factor"] - r0["turns_of_factor"]))
    return r0, r1, d, t


def line(x, y):
    """slope, intercept and rms of the least-squares line y = c + s x, from centered sums"""
    x, y = np.asarray(x, float), np.asarray(y, float)
    xm, ym = x.mean(), y.mean()
    s = ((x - xm) * (y - ym)).sum() / ((x - xm) ** 2).sum()
    return s, ym - s * xm, float(np.sqrt(((y - ym - s * (x - xm)) ** 2).mean()))


def rows_of(path):
    return list(csv.DictReader(open(f"{HERE}/data/{path}")))


def apartin(out):
    """a readings file (solution, J = 0, S/S0 at the middle of the solves' range, ln_factor_apart) for sqrtlaw.py mode, so that
    the stored single tail solves of ladder_law_parts.csv get their mode factor too"""
    parts = rows_of("ladder_law_parts.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["solution", "J", "S_over_S0", "ln_factor"])
        for r in rows_of("ladder_law_parts_at_solutions.csv"):
            n = int(r["solution"])
            x = [(float(q["S_over_S0_from"]) + float(q["to"])) / 2 for q in parts if int(q["solution"]) == n]
            if r["ln_factor_apart"] and x:
                w.writerow([n, 0, f"{np.mean(x):.6f}", r["ln_factor_apart"]])


def amode(src, apart=None):
    """data/ladder_arms_a.csv from the mode factor A(S) that sqrtlaw.py mode writes for each reading: the readings of
    ladder_arms_apart.csv less `left` give A, which takes a reading to S/S0 = 0 (A(0) = 0)"""
    have = {(int(r["solution"]), int(r["J"])): r for r in csv.DictReader(open(src))}
    out = [[m["solution"], 0, m["S_over_S0"], m["S_over_S0"], f"{float(m['ln_factor']) - float(m['left']):.5f}"]
           for m in (csv.DictReader(open(apart)) if apart else [])]
    for r in rows_of("ladder_arms_apart.csv"):
        m = have.get((int(r["solution"]), int(r["J"])))
        if m:
            out.append([r["solution"], r["J"], r["S_over_S0"], m["S_over_S0"], f"{float(m['ln_factor']) - float(m['left']):.5f}"])
    with open(f"{HERE}/data/ladder_arms_a.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["solution", "J", "S_over_S0", "S_over_S0_mode", "A"])
        w.writerows(out)
    print(f"{len(out)} rows into data/ladder_arms_a.csv")


def flat():
    """the reading less the mode factor over the powers J of one solution is one number (range within 0.025 at 8 and 16), and
    the stored solves and the tangent reading agree at S/S0 = 0 (each of the five within 0.03); --mutate=noA leaves A out,
    --mutate=halfA takes half of it: each must exit 1"""
    f = {"noA": 0.0, "halfA": 0.5}.get(OPT.get("mutate"), 1.0)
    A = {(int(q["solution"]), int(q["J"])): float(q["A"]) for q in rows_of("ladder_arms_a.csv")}
    arms = rows_of("ladder_arms_apart.csv")
    bad = 0
    for n in (8, 16):
        v = [float(r["ln_factor"]) - f * A[n, int(r["J"])] for r in arms if int(r["solution"]) == n]
        ok = max(v) - min(v) <= 0.025
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} solution {n}: {len(v)} readings less A, range {max(v) - min(v):.4f} (limit 0.025)")
    apart = {int(r["solution"]): float(r["ln_factor_apart"]) for r in rows_of("ladder_law_parts_at_solutions.csv") if r["ln_factor_apart"]}
    for n in sorted(apart):
        t = min((r for r in arms if int(r["solution"]) == n), key=lambda r: int(r["J"]))
        d = float(t["ln_factor"]) - f * A[n, int(t["J"])] - (apart[n] - f * A[n, 0])
        bad += not abs(d) <= 0.03
        print(f"{'ok  ' if abs(d) <= 0.03 else 'FAIL'} solution {n}: tangent less stored solves at S/S0 = 0: {d:+.4f} (limit 0.03)")
    print("PASS" if not bad else f"{bad} FAILED")
    return int(bool(bad))


def wcompare():
    """the readings at the J of the zero table with the omega terms (ladder_arms_apart.csv) and with the fixed slope times
    d ell (ladder_arms_apart_slope.csv), each less A: ln|tau| at S/S0 = 0, the l-n spread, the turns; then what the fit of
    K over 8..75 in omega alone forecasts for 100, against the reading; only the solutions that the slope-term table has"""
    A = {(int(q["solution"]), int(q["J"])): float(q["A"]) for q in rows_of("ladder_arms_a.csv")}
    both = [{(int(r["solution"]), int(r["J"])): r for r in rows_of(f)} for f in ("ladder_arms_slope_terms.csv", "ladder_arms_apart.csv")]
    z = [q for q in rows_of("ladder_arms_zero.csv") if (int(q["solution"]), int(q["J"])) in both[0]]
    print("solution  J  ln|tau|_0 slope-term  omega-terms  change   spread slope  omega   turns slope  omega")
    lK = [[], []]
    for q in z:
        n, J, w = int(q["solution"]), int(q["J"]), float(q["omega"])
        r = [b[n, J] for b in both]
        v = [float(x["ln_factor"]) - A[n, J] for x in r]
        print(f"{n:>5} {J:>5} {v[0]:14.4f} {v[1]:12.4f} {v[1] - v[0]:+8.4f} {float(r[0]['spread_ln']):10.3f} {float(r[1]['spread_ln']):7.3f} "
              f"{float(r[0]['turns_of_factor']):11.4f} {float(r[1]['turns_of_factor']):7.4f}")
        for i in (0, 1):
            lK[i].append((w, v[i] - float(r[i]["size_condition"])))
    for i, name in ((0, "slope term"), (1, "omega terms")):
        w = np.array([a for a, b in lK[i]])
        y = np.array([b for a, b in lK[i]])
        m = w < 15
        for p, e in ((1.5, 1), (2, 2)):
            b, c, _ = line(w[m] ** -e, y[m] - p * np.log(w[m]))
            print(f"{name}: fit of ln|K| = {p} ln w + c + d/w^{e} over 8..75 misses 100 by {y[-1] - (p * np.log(w[-1]) + c + b * w[-1] ** -e):+.4f}")


def plainline():
    """the stored solves' value at each solution (ln_factor_apart of ladder_law_parts_at_solutions.csv, a line in alpha^2 with the
    source taken out) against the plain line in alpha^2 through the nearest two tail rows of ladder_law_parts.csv at the
    solution's alpha^2, with the error that the rows' spread_ln gives it, and the lines through three and four rows"""
    rows = rows_of("ladder_law_parts.csv")
    print("solution  rows  stored_apart  plain_2  stored - plain_2  error_2  plain_3  plain_4")
    for q in rows_of("ladder_law_parts_at_solutions.csv"):
        n, x = int(q["solution"]), float(q["alpha2"])
        if not q["ln_factor_apart"]:
            continue
        t = sorted((r for r in rows if int(r["solution"]) == n and r["part"] == "tail"), key=lambda r: abs(float(r["alpha2"]) - x))
        out = []
        for k in (2, 3, 4):
            if len(t) < k:
                out.append(None)
                continue
            u = np.array([float(r["alpha2"]) for r in t[:k]]); y = np.array([float(r["ln_size"]) for r in t[:k]])
            b, c, _ = line(u, y)
            out.append(c + b * x)
        u = [float(r["alpha2"]) for r in t[:2]]; e = [float(r["spread_ln"]) for r in t[:2]]
        w = [(u[1] - x) / (u[1] - u[0]), (x - u[0]) / (u[1] - u[0])]
        err = math.hypot(w[0] * e[0], w[1] * e[1])
        fmt = lambda v: f"{v:8.4f}" if v is not None else "       -"
        print(f"{n:>5} {len(t):>5} {float(q['ln_factor_apart']):12.4f} {out[0]:9.4f} {float(q['ln_factor_apart']) - out[0]:+11.4f} {err:10.3f} {fmt(out[1])} {fmt(out[2])}")


def again(n):
    """the stored readings of solution n (two or more J or M) less their mode factor A: one number within 0.03 in ln and 0.01
    in turns, exit 1 when not; --mutate=noA leaves A out and must exit 1 where the J differ"""
    f = 0.0 if OPT.get("mutate") == "noA" else 1.0
    A = {(int(q["solution"]), int(q["J"])): float(q["A"]) for q in rows_of("ladder_arms_a.csv")}
    r = [x for x in rows_of("ladder_arms_apart.csv") if int(x["solution"]) == n]
    v = np.array([float(x["ln_factor"]) - f * A[n, int(x["J"])] for x in r])
    t = np.array([float(x["turns_of_factor"]) for x in r])
    for x, a, b in zip(r, v, t):
        print(f"M {x['M']} J {x['J']} S/S0 {float(x['S_over_S0']):.4f}: ln|tau| less A {a:.4f}, turns {b:.4f}")
    dl, dt = v.max() - v.min(), max(abs(turn(b - t[0])) for b in t)
    ok = dl <= 0.03 and dt <= 0.01
    print(f"solution {n}: range {dl:.4f} in ln (limit 0.03), {dt:.4f} in turns (limit 0.01): {'agree' if ok else 'DISAGREE'}")
    return int(not ok)


def to_zero(r, slope):
    """the reading's ln|tau| at S/S0 = 0: less the mode factor A of ladder_arms_a.csv with --law=A, else less slope sqrt(S/S0)"""
    if OPT.get("law") == "A":
        a = {(int(q["solution"]), int(q["J"])): float(q["A"]) for q in rows_of("ladder_arms_a.csv")}
        return float(r["ln_factor"]) - a[int(r["solution"]), int(r["J"])]
    return float(r["ln_factor"]) - slope * float(r["S_over_S0"]) ** 0.5


def zero(slope):
    """ln|tau| taken to S/S0 = 0 with ln|tau| = c + slope sqrt(S/S0): the apart columns of ladder_law_parts_at_solutions.csv
    at the middle of their S/S0 range, and the tangent's readings of ladder_arms_apart.csv at the smallest J of each solution"""
    parts = rows_of("ladder_law_parts.csv")
    apart = {int(r["solution"]): r for r in rows_of("ladder_law_parts_at_solutions.csv")}
    arms = {}
    for r in rows_of("ladder_arms_apart.csv"):
        arms.setdefault(int(r["solution"]), []).append(r)
    mid = lambda n: np.mean([(float(r["S_over_S0_from"]) + float(r["to"])) / 2 for r in parts if int(r["solution"]) == n] or [np.nan])
    ZHEAD = ("solution omega ell alpha2 J S_over_S0 slope ln_tau_read ln_tau_0 ln_K_0 turns_tau turns_K spread_ln ln_tau_apart_0 "
             "ln_K_apart_0 turns_tau_apart turns_K_apart").split()
    table = []
    print(f"slope {slope} per sqrt(S/S0); apart = ln_factor_apart, read at the middle of its S/S0 range")
    print("solution  x_apart  apart  apart_to_0  x_tangent  J   tangent  tangent_to_0  spread_l_n  tangent_to_0 - apart_to_0  turns_apart  turns_tangent  difference")
    for n in sorted(arms):
        r = min(arms[n], key=lambda r: int(r["J"]))
        x, xt = mid(n), float(r["S_over_S0"])
        ap, ta = (apart.get(n, {}).get(c) for c in ("ln_factor_apart", "turns_of_factor_apart"))
        A0 = None
        if OPT.get("law") == "A":
            A0 = {(int(q["solution"]), int(q["J"])): float(q["A"]) for q in rows_of("ladder_arms_a.csv")}.get((n, 0))
            ap = ap if A0 is not None else None
        fix = A0 if A0 is not None else slope * x**0.5
        a0 = float(ap) - fix if ap else float("nan")
        t0 = to_zero(r, slope)
        f = lambda v: f"{v:.6f}"
        ak = apart.get(n, {}).get("ln_K_apart") if A0 is not None or OPT.get("law") != "A" else None
        table.append(dict(zip(ZHEAD, [n, r["omega"], r["l"], r["alpha2"], r["J"], r["S_over_S0"], OPT.get("law") or slope, r["ln_factor"], f(t0),
                                     f(t0 - float(r["size_condition"])), r["turns_of_factor"], r["turns_of_K"], r["spread_ln"],
                                     f(a0) if ap else "", f(float(ak) - fix) if ak else "", ta or "",
                                     apart.get(n, {}).get("turns_of_K_apart", "")])))
        print(f"{n:>5} {x:9.3f} {float(ap or 'nan'):8.3f} {a0:9.3f} {xt:9.3f} {r['J']:>5} {float(r['ln_factor']):8.3f} {t0:9.3f} "
              f"{float(r['spread_ln']):9.3f} {t0 - a0:9.3f}  "
              + (f"{float(ta):9.4f} {float(r['turns_of_factor']):9.4f} {float(r['turns_of_factor']) - float(ta):9.4f}" if ta else ""))
    if "write" in OPT:
        with open(f"{HERE}/data/ladder_arms_zero.csv", "w", newline="") as fh:
            o = csv.DictWriter(fh, ZHEAD, lineterminator="\n")
            o.writeheader()
            o.writerows(table)
    if OPT.get("law") == "A":
        return
    print("\nsingle tail solves of ladder_law_parts.csv, each taken to zero at the middle of its own S/S0 range;"
          " the line in alpha^2 is taken to the solution's alpha^2")
    print("solution rows  at_solution_raw  at_solution_zero  slope_raw  slope_zero  (per unit alpha^2)")
    for n in sorted({int(r["solution"]) for r in parts}):
        t = [r for r in parts if int(r["solution"]) == n and r["part"] == "tail"]
        if len(t) < 2 or n not in apart:
            continue
        a2 = np.array([float(r["alpha2"]) for r in t])
        raw = np.array([float(r["ln_size"]) for r in t])
        z = raw - slope * np.sqrt([(float(r["S_over_S0_from"]) + float(r["to"])) / 2 for r in t])
        (sr, cr, _), (sz, cz, _) = line(a2, raw), line(a2, z)
        a = float(apart[n]["alpha2"])
        print(f"{n:>5} {len(t):4d} {cr + sr * a:14.3f} {cz + sz * a:16.3f} {sr:10.2f} {sz:10.2f}")


def shift():
    """the angle of the tangent's tail factor minus the apart angle, at solutions 8..28, against five variables"""
    z = {int(r["solution"]): r for r in csv.DictReader(open(f"{HERE}/data/ladder_arms_zero.csv"))}
    sols = [n for n in (8, 12, 16, 20, 28) if z[n]["turns_tau_apart"]]
    y = [float(z[n]["turns_tau"]) - float(z[n]["turns_tau_apart"]) for n in sols]
    om = [float(z[n]["omega"]) for n in sols]
    ell = [float(z[n]["ell"]) for n in sols]
    k = [math.tanh(2 * o / math.exp(e)) for o, e in zip(om, ell)]
    print("solution", *sols, "\nshift   ", *[f"{v:+.4f}" for v in y])
    for name, x in (("omega", om), ("ln(k/k8)", [math.log(v / k[0]) for v in k]), ("ln omega", [math.log(o) for o in om]),
                    ("ell", ell), ("k", k)):
        b, a, r = line(x, y)
        print(f"{name:9} slope {b:+.5f} intercept {a:+.5f} rms {r:.5f}")
    print("five points and two parameters each: the rms values do not tell the variables apart")


def rate():
    """the angle of tau and of K between neighbouring solutions, per unit omega, against 1/21.8 turns per omega"""
    z = list(csv.DictReader(open(f"{HERE}/data/ladder_arms_zero.csv")))
    print("  from    to  omega_mid  d turns(tau)/d omega  d turns(K)/d omega   (first-order rate -1/21.8 = %+.4f)" % (-1 / 21.8))
    for r, q in zip(z, z[1:]):
        dw = float(q["omega"]) - float(r["omega"])
        print(f"{r['solution']:>6}{q['solution']:>6}{(float(q['omega']) + float(r['omega'])) / 2:10.3f}"
              f"{(float(q['turns_tau']) - float(r['turns_tau'])) / dw:22.4f}{(float(q['turns_K']) - float(r['turns_K'])) / dw:21.4f}")
    a, b = z[0], z[-1]
    print(f"over {a['solution']} to {b['solution']}: {(float(b['turns_tau']) - float(a['turns_tau'])) / (float(b['omega']) - float(a['omega'])):+.4f}"
          f" turns of tau per unit omega, one turn per {(float(b['omega']) - float(a['omega'])) / (float(a['turns_tau']) - float(b['turns_tau'])):.1f} in omega")


def kfit(slope, lo, hi):
    """ln|K| = ln|tau| - size condition, both at S/S0 = 0, for the smallest J of each solution: as a line in ell = ln(2 omega /
    artanh k), in ln omega and in omega over the solutions lo..hi (the others are predicted by the line)"""
    arms = {}
    for r in rows_of("ladder_arms_apart.csv"):
        arms.setdefault(int(r["solution"]), []).append(r)
    rs = [min(arms[n], key=lambda r: int(r["J"])) for n in sorted(arms)]
    n = np.array([int(r["solution"]) for r in rs])
    ln0 = np.array([to_zero(r, slope) for r in rs])
    lK = ln0 - np.array([float(r["size_condition"]) for r in rs])
    X = {"ell": [float(r["l"]) for r in rs], "ln omega": np.log([float(r["omega"]) for r in rs]), "omega": [float(r["omega"]) for r in rs]}
    print("solution  ell  omega  ln|tau|_0  ln|K|_0")
    for i, r in enumerate(rs):
        print(f"{n[i]:>5} {float(r['l']):7.4f} {float(r['omega']):8.4f} {ln0[i]:8.3f} {lK[i]:8.3f}")
    use = (n >= lo) & (n <= hi)
    for lab, x in X.items():
        x = np.asarray(x)
        s, c, e = line(x[use], lK[use])
        miss = lK - (c + s * x)
        print(f"ln|K|_0 against {lab:9s} over {lo}..{hi}: slope {s:7.4f} intercept {c:8.4f} rms {e:.4f}; misses of the others "
              + " ".join(f"{m}:{d:+.3f}" for m, d, u in zip(n, miss, use) if not u))
    w = np.asarray(X["omega"])
    for p, q in ((1.5, 1), (2.0, 2)):
        y = lK - p * np.log(w)
        s, c, e = line(w[use] ** -q, y[use])
        miss = y - (c + s * w**-q)
        print(f"ln|K|_0 = {p:g} ln omega + {c:.4f} {s:+.3f}/omega^{q} over {lo}..{hi}: rms {e:.4f}; misses of the others "
              + " ".join(f"{m}:{d:+.3f}" for m, d, u in zip(n, miss, use) if not u))


def lawfit(n):
    """the rows of one solution at several J: ln|tau| against sqrt(S/S0) and five other powers, 1/J, each as a line, for the
    mean of the two readings and for l and n alone; and S/S0 against J"""
    r = sorted((r for r in rows_of("ladder_arms_apart.csv") if int(r["solution"]) == n), key=lambda r: int(r["J"]))
    J = np.array([float(x["J"]) for x in r])
    x = np.array([float(x["S_over_S0"]) for x in r])
    print(f"solution {n}: J {list(J.astype(int))}, S/S0 {np.round(x, 4).tolist()}")
    for name, col in (("mean", "ln_factor"), ("l", "ln_factor_l"), ("n", "ln_factor_n")):
        y = np.array([float(q[col]) for q in r])
        print(f"{name}: ln|tau| = {', '.join(f'{c:.3f}' for c in y)}")
        for lab, f in (("x^0.25", x**0.25), ("x^0.5", x**0.5), ("x^0.75", x**0.75), ("x", x), ("1/J", 1 / J)):
            s, c, e = line(f, y)
            print(f"   against {lab:7s}: limit {c:8.4f} slope {s:7.4f} rms {e:.4f}")
    s, c, e = line(J[J >= 120], 1 / x[J >= 120])
    print(f"1/(S/S0) against J (J >= 120): slope {s:.5f} per power, zero at J = {-c / s:.1f}, rms {e:.4f}")
    print("local exponent of S/S0 in J:", np.round(-np.diff(np.log(x)) / np.diff(np.log(J)), 3).tolist())


def reach(state, Js):
    """S/S0 of the top power j = J of the tail's growth at this state's shape, for each J of Js"""
    M, J0, a, w, Y0 = read_state(state)
    k = shape(Y0, w)[0]
    S0 = tail.action(k)[1]
    for J in Js:
        lt, S = tail.late(k, w, a, np.array([J]), at=True, top=3 * S0)
        print(f"J {J:5d} S/S0 {float(S[0] / S0):.4f}")


def main():
    a = [x for x in ARGS if not x.startswith("--")]
    if a[:1] == ["reach"]:
        return reach(a[1], [int(x) for x in OPT["Js"].split(",")])
    if a[:1] == ["plainline"]:
        return plainline()
    if a[:1] == ["wcompare"]:
        return wcompare()
    if a[:1] == ["again"]:
        sys.exit(again(int(a[1])))
    if a[:1] == ["flat"]:
        sys.exit(flat())
    if a[:1] == ["amode"]:
        return amode(OPT["mode"], OPT.get("apart"))
    if a[:1] == ["apartin"]:
        return apartin(OPT["out"])
    if a[:1] == ["zero"]:
        return zero(float(OPT.get("slope", 0.9055)))
    if a[:1] == ["agree"]:
        r = [reading(int(a[1]), st, OPT.get(f"log{i}"), int(OPT.get("threads", 1)), floor=float(OPT.get("floor", 5))) for i, st in ((1, a[2]), (2, a[3]))]
        d = abs(r[0]["ln_factor"] - r[1]["ln_factor"])
        t = abs(turn(r[0]["turns_of_factor"] - r[1]["turns_of_factor"]))
        ok = d <= float(OPT.get("tol_ln", 0.03)) and t <= float(OPT.get("tol_turns", 0.01))
        print(f"M {r[0]['M']} J {r[0]['J']} ln {r[0]['ln_factor']:.4f} turns {r[0]['turns_of_factor']:.4f}  |  M {r[1]['M']} J {r[1]['J']} "
              f"ln {r[1]['ln_factor']:.4f} turns {r[1]['turns_of_factor']:.4f}: differ by {d:.4f} in ln, {t:.4f} in turns: "
              f"{'agree' if ok else 'DISAGREE'}")
        sys.exit(int(not ok))
    if a[:1] == ["rate"]:
        return rate()
    if a[:1] == ["shift"]:
        return shift()
    if a[:1] == ["kfit"]:
        return kfit(float(OPT.get("slope", 0.9055)), int(OPT.get("lo", 8)), int(OPT.get("hi", 1000)))
    if a[:1] == ["law"]:
        return lawfit(int(a[1]))
    if a == ["check"]:
        e = planted()
        print(f"planted tau: error in ln|tau| {e[0]:.3e}, in turns {e[1]:.3e}, mutate={mutate or 'none'}")
        sys.exit(int(max(e) > 1e-9))
    if "digits" in OPT:
        r0, r1, d, t = digits(int(a[0]), a[1], float(OPT["digits"]), int(OPT.get("threads", 1)))
        print(f"eps {OPT['digits']}: ln_factor {r0['ln_factor']:.12f} -> {r1['ln_factor']:.12f}, change {d:.3e}, turns change {t:.3e}, "
              f"digits lost {np.log10(max(d, 1e-300) / float(OPT['digits'])):.1f}")
        return
    r = reading(
        int(a[0]),
        a[1],
        OPT.get("log"),
        int(OPT.get("threads", 1)),
        float(OPT.get("slope", 1.54)),
        float(OPT.get("slope_tau", 0)),
        0.0,
        float(OPT.get("floor", 5)),
        int(OPT.get("powers", 1)),
        OPT.get("wterms"),
    )
    print(*(f"{k}={v:.5f}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()))
    if "write" in OPT:
        write(r)


if __name__ == "__main__":
    main()
