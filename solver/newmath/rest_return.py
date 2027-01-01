#!/usr/bin/env python3
"""The wave that a rest carries from one reversal to the next (notes/REST_RETURN.md, #1326).

Notation as in rest_wave.py: n = D - 2, w0 = 2 arcoth sqrt(D-1), mu = n h/(2 w0), m^2 = 2 - n/4, rho and eta the distance from O and the boost angle in
a rest, b the core's distance from O. A wave that repeats with the solution and is smooth at the light cone is, in mode q = 0, 1, ..., e^(-lam eta) J_(-lam)(m rho)
with lam = mu + i nu, nu = 2 pi (q + 1/2)/w0. Split into Hankel functions, J_(-lam) = (e^(i pi lam) H1 + e^(-i pi lam) H2)/2, the wave that leaves the core
and the one that arrives at the next reversal differ by T_q = e^(i pi lam) H1_lam(m b) / (e^(-i pi lam) H2_lam(m b)).

Run from the repository's root as `python3 solver/newmath/rest_return.py CMD DIR`. A CMD exits 1 when a bar is missed, and each --mutate= must exit 1.

  split DIR [--mutate=mass|period]   the 16 modes that are smooth at the light cone, fitted on the ring 0.35 to 0.6 b, against the leftover in every third of the
                                     rest and in three bands of the distance from O
  ratio DIR [--mutate=index]         |T_q| and its phase for the solved states: the same number for the solutions of one D, and how it moves with b
  level DIR [--mutate=fixed_b|ray|turns] the level curve of ln|T_0| through solution 3 in the (h, b) plane, and where 2 turns of arg T_0 along it put solutions 2 and 4

DIR holds the raw folders that rest_wave.py lists. The rows go to rest_return.csv. Float64 for the fits, mpmath (90 digits) for the Hankel functions."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "rest_return.csv")
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
FIELDS = ["table", "D", "solution", "at", "name", "value"]
TABLES = ("split", "ratio", "level")
STATES = ((2, 4.0), (3, 4.0), (4, 4.0), (3, 3.5), (4, 3.5), (3, 5.0), (4, 5.0), (4, 5.5), (3, 5.4), (5, 6.0))
EXTRA = {(2, 4.0): "I1326-quiet-mm5/s2_D4_M96.rts"}
BANDS = ((0.2, 0.35), (0.35, 0.6), (0.6, 0.85))
MIDDLE_BAR = 0.9        # least correlation of the fitted wave with the leftover, in the middle and the last third of the rest
PHASE_BAR, SIZE_BAR = 0.02, 0.3     # most spread of arg T_0 (turns) and of ln|T_0| between the solutions of one D

sys.path.insert(0, HERE)
import rest_wave as rw  # noqa: E402


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


def save(table, rows):
    if MUT:
        return
    old = [r for r in csv.DictReader(open(CSV)) if r["table"] != table] if os.path.exists(CSV) else []
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(old + [dict(zip(FIELDS, (table,) + r)) for r in rows], key=lambda r: TABLES.index(r["table"])))


def rest(directory, key):
    path = rw.STATES.get(key) or rw.BLIND.get(key) or EXTRA[key]
    return rw.Rest(directory, key, path)


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1])


def split(directory, K=16):
    rows, ok = [], True
    print(f"{'solution':>8} {'D':>5} {'misfit':>7} " + " ".join(f"{f'{lo}-{hi} b':>11}" for lo, hi in BANDS) + "   ring third 1/2/3 (correlation)")
    for key in STATES:
        S = rest(directory, key)
        P = S.points()
        ring = rw.ring_of(S)
        M = rw.March(S.D, S.h * (1.03 if MUT == "period" else 1), P[1].max())
        u = P[2] * np.exp((M.mu - S.mu) * P[0])
        c, fit = rw.solve_cone(M, ring[0], ring[1], ring[2] * np.exp((M.mu - S.mu) * ring[0]))
        model = M.rows(P[0], P[1]) @ M.modes(K) @ c
        rho = np.sqrt(P[1])
        eta = P[0] - np.log(rho)
        got = []
        for lo, hi in BANDS:
            j = (rho > lo * S.b) & (rho < hi * S.b)
            got.append(corr(u[j], model[j]) if j.sum() > 10 else float("nan"))
        j = (rho > BANDS[0][0] * S.b) & (rho < BANDS[1][1] * S.b)
        q = np.quantile(eta[j], [0, 1 / 3, 2 / 3, 1])
        thirds = [corr(u[j][(eta[j] >= a) & (eta[j] <= b)], model[j][(eta[j] >= a) & (eta[j] <= b)]) for a, b in zip(q[:-1], q[1:])]
        print(f"{key[0]:>8} {S.D:>5g} {fit:7.3f} " + " ".join(f"{v:11.3f}" for v in got) + "   " + " ".join(f"{v:.3f}" for v in thirds))
        rows += [(f"{S.D:g}", key[0], "ring", "misfit", f"{fit:.4f}")]
        rows += [(f"{S.D:g}", key[0], f"{lo}-{hi}b", "corr", f"{v:.4f}") for (lo, hi), v in zip(BANDS, got)]
        rows += [(f"{S.D:g}", key[0], f"third{i + 1}", "corr", f"{v:.4f}") for i, v in enumerate(thirds)]
        ok &= min(thirds[1:]) > MIDDLE_BAR
    verdict(ok, f"the fitted wave follows the leftover with correlation above {MIDDLE_BAR} in the middle and last third of the rest, at all {len(STATES)} states")
    save("split", rows)
    return 0 if ok else 1


def ratio(directory, Q=4):
    import mpmath as mp
    mp.mp.dps = 90
    rows, table = [], {}
    for key in STATES:
        S = rest(directory, key)
        mu = S.mu * (1.1 if MUT == "index" else 1)
        T = []
        for q in range(Q):
            nu = 2 * math.pi * (q + 0.5) / S.w0
            lam = mp.mpc(mu, nu)
            x = S.m * S.b
            r = mp.exp(1j * mp.pi * lam) * mp.hankel1(lam, x) / (mp.exp(-1j * mp.pi * lam) * mp.hankel2(lam, x))
            T.append((float(mp.log(abs(r))), float(mp.arg(r) / (2 * mp.pi)), nu))
        table[key] = (S, T)
        nu0 = math.pi / S.w0

        def ln_t0(mu, x):
            lam = mp.mpc(mu, nu0)
            return float(mp.log(abs(mp.exp(1j * mp.pi * lam) * mp.hankel1(lam, x) / (mp.exp(-1j * mp.pi * lam) * mp.hankel2(lam, x)))))
        x, e = S.m * S.b, 0.05
        slopes = ((ln_t0(mu, x * (1 + e)) - ln_t0(mu, x * (1 - e))) / (math.log(1 + e) - math.log(1 - e)), (ln_t0(mu * (1 + e), x) - ln_t0(mu * (1 - e), x)) / (2 * e * mu))
        rows += [(f"{S.D:g}", key[0], "q0", nm, f"{v:.4f}") for nm, v in zip(("dln_T_dln_b", "dln_T_dmu"), slopes)]
        print(f"solution {key[0]} D {S.D:g}: d ln|T_0| / d ln b {slopes[0]:+.3f}, / d mu {slopes[1]:+.3f}")
        rows += [(f"{S.D:g}", key[0], f"q{q}", nm, f"{v:.5f}") for q, (a, p, nu) in enumerate(T) for nm, v in (("ln_abs_T", a), ("turn_T", p), ("minus_pi_nu", -math.pi * nu))]
        rows += [(f"{S.D:g}", key[0], "state", nm, f"{v:.5f}") for nm, v in (("h", S.h), ("b", S.b), ("mu", S.mu))]
        print(f"solution {key[0]} D {S.D:g}: h {S.h:.4f} b {S.b:.3f} mu {S.mu:.3f}; " + "; ".join(f"q{q}: ln|T| {a:.3f} (-pi nu {-math.pi * nu:.3f}) arg {p:+.3f} turn" for q, (a, p, nu) in enumerate(T)))
    ok = True
    for D in sorted({k[1] for k in STATES}):
        ks = [k for k in STATES if k[1] == D]
        if len(ks) < 2:
            continue
        a, p = [table[k][1][0][0] for k in ks], [(table[k][1][0][1] + 0.5) % 1 - 0.5 for k in ks]
        da, dp = max(a) - min(a), max(p) - min(p)
        rows.append((f"{D:g}", "", "q0", "spread_ln_abs_T", f"{da:.4f}"))
        rows.append((f"{D:g}", "", "q0", "spread_turn_T", f"{dp:.4f}"))
        ok &= verdict(da < SIZE_BAR and dp < PHASE_BAR,
                      f"D {D:g}, solutions {','.join(str(k[0]) for k in ks)}: b from {min(table[k][0].b for k in ks):.2f} to {max(table[k][0].b for k in ks):.2f}; "
                      f"ln|T_0| spread {da:.3f} (bar {SIZE_BAR}), arg T_0 spread {dp:.4f} turn (bar {PHASE_BAR})")
    save("ratio", rows)
    return 0 if ok else 1


def level(directory):
    """the level curve ln|T_0| = its value at solution 3 in the (h, b) plane, and the solutions that sit 2 turns of arg T_0 along it"""
    import mpmath as mp
    mp.mp.dps = 60
    rows, ok = [], True
    for D in (3.5, 4.0, 5.0):
        S = rest(directory, (3, D))
        nu0 = math.pi / S.w0

        def t0(h, b):
            lam = mp.mpc(S.n * h / (2 * S.w0), nu0)
            return mp.exp(1j * mp.pi * lam) * mp.hankel1(lam, S.m * b) / (mp.exp(-1j * mp.pi * lam) * mp.hankel2(lam, S.m * b))
        lnT = lambda h, b: float(mp.log(abs(t0(h, b))))    # noqa: E731
        C = lnT(S.h, S.b)
        path = {0.0: (S.h, S.b, 0.0)}
        for sign in (1, -1):
            h, b, turns, last = S.h, S.b, 0.0, float(mp.arg(t0(S.h, S.b)) / (2 * mp.pi))
            for i in range(1, 400):
                h1 = h * (1 + sign * 0.01)
                b = b if MUT == "fixed_b" else b * h1 / h if MUT == "ray" else float(mp.findroot(lambda x: lnT(h1, x) - C, b * h1 / h, tol=1e-25, verify=False))
                now = float(mp.arg(t0(h1, b)) / (2 * mp.pi))
                turns += (now - last + 0.5) % 1 - 0.5
                h, last = h1, now
                path[sign * i] = (h, b, turns)
                if turns * sign > 2.6 or not 0.3 * S.h < h < 3 * S.h:
                    break
        ks = sorted(path)
        hs, bs, ts = (np.array([path[k][j] for k in ks]) for j in range(3))
        step = 1.0 if MUT == "turns" else 2.0
        print(f"D {D:g}: C = ln|T_0| = {C:.4f} at solution 3 (h {S.h:.4f}, b {S.b:.3f}); level curve h {hs.min():.2f} to {hs.max():.2f}, b {bs.min():.2f} to {bs.max():.2f}, {ts.min():+.2f} to {ts.max():+.2f} turns of arg T_0")
        for k in (2, 4):
            if (k, D) not in [(2, 4.0), (4, 3.5), (4, 4.0), (4, 5.0)]:
                continue
            R = rest(directory, (k, D))
            want = step * (k - 3)
            j = np.argsort(ts)
            h_pred, b_pred = float(np.interp(want, ts[j], hs[j])), float(np.interp(want, ts[j], bs[j]))
            eh, eb = h_pred / R.h - 1, b_pred / R.b - 1
            rows += [(f"{D:g}", k, "level", nm, f"{v:.5f}") for nm, v in (("h_solved", R.h), ("h_pred", h_pred), ("b_solved", R.b), ("b_pred", b_pred), ("C", C))]
            ok &= verdict(abs(eh) < 0.05, f"D {D:g} solution {k}: h solved {R.h:.4f}, from the level curve {h_pred:.4f} ({eh:+.1%}); b {R.b:.3f} against {b_pred:.3f} ({eb:+.1%}); ln|T_0| there {lnT(R.h, R.b):.3f} against C {C:.3f}")
    save("level", rows)
    return 0 if ok else 1


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) < 2 or args[0] not in ("split", "ratio", "level"):
        sys.exit(__doc__)
    return {"split": split, "ratio": ratio, "level": level}[args[0]](args[1])


if __name__ == "__main__":
    sys.exit(main())
