"""Independent check of the derived S (#1126 step 2): the coefficient profile of form S's horizon series against n S0.

derive_s.py derives S0 = ln((1 - z)/z)/2 from form S's leading large-n balance, so in the Moebius variable
t = (1 - z)/(1 + a z) the fast factor is E = ((1 + a) t/(1 - t))^(n/2), and E^j's coefficient of t^k is
(1 + a)^m Gamma(k)/(Gamma(m) Gamma(k - m + 1)), m = j n/2, whose ratio from k to k + 1 is k/(k - m + 1). By the saddle
point of the Cauchy integral this is the statement d ln|y_k|/dk = -ln t_k with k = n t_k S_t(t_k): the profile's growth
rate is set by n S'. Nothing here is fitted: m comes from D alone, and the profile from the state's horizon data.

The profile is that of the Moebius horizon series of a converged state (U, V, X and c in t, data Q_0 = 2 m_h, c_0 = 1,
omega = 2 pi/Delta), computed by mobius_mp.py (wip/large-d-inner, solver/inner_large_d/, the mpmath reference of
form_s.rs horizon_mob, which shares no code with derive_s.py) at --dps digits. With |y_k| the 2-norm over the theta
points, the measured rate g_k = ln(|y_(k+1)|/|y_k|) is put in the form of a local exponent,
m(k) = k + 1 - k |y_k|/|y_(k+1)|, which is exactly m on E^j's coefficients and m + O(1) on E^j A_j, A_j smooth.

Pass criteria, fixed before the first run on a state:
  - over the window k in [0.6 n, ks - 1], f_k = m(k)/(n/2) sits at a nonzero integer j_k (the band E^j_k that
    dominates order k): the median of |f_k - j_k| is at most 0.10, at least 80% of the orders have |f_k - j_k| <= 0.10,
    and no such order has j_k = 0. Orders where two --dps runs disagree by more than 1e-3 in log10 are dropped as the
    rounding floor; a field with more than half its window dropped is reported as floor, not as a pass.
  - controls: the same statistic with n -> 1.2 n and n -> 0.8 n must FAIL (a profile that fits any n does not single
    out S0).
  - planted truth (--planted): Y = 1/(1 - t/2) + 1e-30 E A_1 + 1e-32 E^2 A_2 with A_1 = (1 + t)^(-1/2), A_2 = e^t,
    at D 250 (a = 0, ks 420) and D 1000 (a = 8, ks 1500), goes through the same statistic: it PASSes with plateaus at
    j = 1 and 2, and every control FAILs. --mutate=planted plants E at m = 0.85 n/2 (and E^2 at twice that), and the
    planted check must FAIL.

    python3 profile_s.py --planted [--mutate=planted]
    python3 profile_s.py --x0check --mobius DIR [--dps P]
    python3 profile_s.py STATE.npz --mobius DIR [--ks K] [--hmob A] [--two_pi exact|dd] [--dmat exact|hp] [--dps P]
        [--dps2 P2 | --compare OTHER.json] [--load RUN.json] [--out OUT.json] [--coef COEF.npz] [--mutate=de1]

--hmob A forms the series in t = (1 - z)/(1 + A z) instead of the state's own Moebius a (the horizon data do not
depend on a). --two_pi dd forms omega with hp's 2 pi (multidouble's DD::TWO_PI, 9.5e-34 relative from 2 pi, which hp
uses in every lane) instead of 2 pi at the working precision; the converged states solve hp's equations, so a
comparison with their rows needs it. --dmat hp forms the series with hp's d/dtheta matrices as its quad- and
octo-double lanes apply them, hi + lo + c (hp/form_s.py dmat_even, driver.dmat_odd and dmat_corr: the double-double
values of 40-digit sums and their f64 remainders from 80 digits, good to about 2^-159), instead of the exact ones.
With --dmat hp the series carries hp's own X_0 equation (form_s.rs horizon_mob): (omega D_e + kappa) X_0 = q_0 - omega D_e 1, kappa =
-q_0 - (n - 1), D_e the matrix applied. Its rows sum to its own rounding, not to 0, and mobius_mp.py, which shares the equations
with the vectorized versions but takes D_e as exact, leaves the last term out; without it the series' orders 1-4 sit 3.7e-58 relative off
hp's at D 1000 (#1129, #1140). The term is put in the right side of mobius_mp's first solve, the X_0 solve of
horizon(), which is asserted to be that solve. Each run with --dmat hp then checks hp's X_0 row (equation above) on the series' X_0 to
10^-(dps - 15) relative, the right side's size (a run whose bar is not 1000 times below the term cannot see it: reported, not judged);
--mutate=de1 drops the term and that check must fail. --x0check runs the check and its control on a synthetic state (no STATE.npz):
hp's matrices with the term pass, without it fail, and the term moves X_0 and every order after it.
--compare takes the rounding floor from another run's --out file (same state and ks, another --dps), so that the two
precisions can run as separate processes; --load FILE judges a run's --out file again without recomputing it.
--coef saves the series coefficients (U, V, X, c, G by order and theta point, as decimal strings at the run's digits)
for the band split of step 3. A field with no orders in the window (ks <= 0.6 n) is reported as empty and fails.

DIR holds mobius_mp.py (git show origin/wip/large-d-inner:solver/inner_large_d/mobius_mp.py). Exit status 1 when a
check fails.
"""
import json
import math
import sys
import time

import mpmath as mp
import numpy as np

BAR, CTL = 0.10, (1.2, 0.8)


def opts(argv):
    o, pos, i = {}, [], 0
    while i < len(argv):
        a = argv[i]
        if a.startswith("--") and "=" in a:
            k, v = a[2:].split("=", 1)
            o[k] = v
        elif a.startswith("--") and a[2:] in ("planted", "x0check"):
            o[a[2:]] = "1"
        elif a.startswith("--"):
            o[a[2:]] = argv[i + 1]
            i += 1
        else:
            pos.append(a)
        i += 1
    return o, pos


def stat(lnorm, n, ks, lo, drop=()):
    """median and in-bar fraction of |f - round f|, f = m(k)/(n/2), the plateaus' j, and whether j = 0 occurs"""
    dev, js = [], {}
    for k in range(lo, ks):
        if k in drop:
            continue
        f = (k + 1 - k * math.exp(lnorm[k] - lnorm[k + 1])) / (n / 2)
        j = int(round(f))
        dev.append(abs(f - j))
        if abs(f - j) <= BAR:
            js[j] = js.get(j, 0) + 1
    if not dev:
        return None
    dev = np.array(dev)
    return dict(median=float(np.median(dev)), frac=float(np.mean(dev <= BAR)), plateaus=js, orders=len(dev))


def passes(s):
    return s is not None and s["median"] <= BAR and s["frac"] >= 0.8 and 0 not in s["plateaus"]


def judge(lnorms, n, ks, drop=None):
    """per field: the statistic at n, the controls at 1.2 n and 0.8 n, and the verdict"""
    out, ok = {}, True
    lo = int(math.ceil(0.6 * n))
    for nm, ln in lnorms.items():
        dr = drop[nm] if drop else set()
        s = stat(ln, n, ks, lo, dr)
        ctl = [stat(ln, f * n, ks, lo, dr) for f in CTL]
        floor = len(dr) > (ks - lo) / 2
        v = "empty" if s is None else ("floor" if floor else ("PASS" if passes(s) else "FAIL"))
        cv = ["PASS" if passes(c) else "FAIL" for c in ctl]
        ok &= v in ("PASS", "floor") and all(c == "FAIL" for c in cv)
        out[nm] = dict(window=(lo, ks - 1), dropped=len(dr), stat=s, verdict=v, controls=dict(zip(map(str, CTL), ctl)),
                       control_verdicts=cv)
    return out, ok


def show(res):
    for key, r in res.items():
        s, c = r["stat"], r["controls"]
        if s is None:
            print("  %-2s k %5d..%-5d: no orders in the window" % (key, r["window"][0], r["window"][1]))
            continue
        pl = " ".join("j=%d:%d" % kv for kv in sorted(s["plateaus"].items()))
        print("  %-2s k %5d..%-5d dropped %4d  median|f-j| %.4f in-bar %.2f [%s] %-5s  controls 1.2n %.3f/%.2f "
              "0.8n %.3f/%.2f %s" % (key, r["window"][0], r["window"][1], r["dropped"], s["median"], s["frac"], pl,
                                     r["verdict"], c["1.2"]["median"], c["1.2"]["frac"], c["0.8"]["median"],
                                     c["0.8"]["frac"], "/".join(r["control_verdicts"])), flush=True)


def series_mul(A, B, K):
    return [mp.fsum(A[i] * B[k - i] for i in range(k + 1)) for k in range(K)]


def e_coef(m, a, K):
    """coefficients of ((1 + a) t/(1 - t))^m for integer m"""
    out = []
    for k in range(K):
        out.append(mp.mpf(0) if k < m else (1 + a) ** m * mp.binomial(k - 1, m - 1))
    return out


def planted(mutate):
    mp.mp.dps = 120
    ok = True
    for D, a, ks in ((250, 0, 420), (1000, 8, 1500)):
        n = D - 2
        m1 = int(round((0.85 if mutate else 1.0) * n / 2))
        a = mp.mpf(a)
        Y0 = [mp.mpf(2) ** (-k) for k in range(ks + 2)]
        A1 = [mp.mpf(1)]
        for k in range(1, ks + 2):
            A1.append(A1[-1] * (mp.mpf(-0.5) - (k - 1)) / k)
        A2 = [1 / mp.factorial(k) for k in range(ks + 2)]
        E1 = e_coef(m1, a, ks + 2)
        E2 = e_coef(2 * m1, a, ks + 2)
        P1 = series_mul(E1, A1, ks + 2)
        P2 = series_mul(E2, A2, ks + 2)
        y = [Y0[k] + mp.mpf("1e-30") * P1[k] + mp.mpf("1e-32") * P2[k] for k in range(ks + 2)]
        ln = [float(mp.log(abs(v))) for v in y]
        res, oki = judge({"Y": ln}, n, ks)
        print("planted D %d a %s ks %d%s:" % (D, a, ks, " (E planted at m = 0.85 n/2)" if mutate else ""))
        show(res)
        ok &= oki
    print("planted:", "PASS" if ok else "FAIL")
    return ok


def load_state(path):
    d = np.load(path, allow_pickle=True)
    mt = json.loads(str(d["meta"]))
    parts = [d[k] for k in ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7") if k in d.files]
    M, K = int(mt["M"]), len(mt["nodes"])
    o = 2 * M + 3 * M * K

    def full(i):
        s = mp.mpf(0)
        for p in parts:
            s += mp.mpf(float(p[i]))
        return s

    return mt, [full(o + i) for i in range(M)], full(len(parts[0]) - 1)


# 2 pi as hp forms omega = 2 pi/Delta in every lane: multidouble dd.rs DD::TWO_PI, which the quad- and octo-double
# lanes extend exactly (Lane::splat of a DD), so hp's omega carries 2 pi to 9.5e-34 relative
TWO_PI_DD = (6.283185307179586, 2.4492935982947064e-16)


def two_pi_of(kind):
    """2 pi in omega: "exact" (mp.pi at the working precision) or "dd" (hp's DD::TWO_PI, hi + lo exactly)"""
    if kind == "dd":
        return mp.mpf(TWO_PI_DD[0]) + mp.mpf(TWO_PI_DD[1])
    assert kind == "exact", "--two_pi exact|dd"
    return 2 * mp.pi


def hp_dmat_vals(M, dps):
    """hp's folded d/dtheta sums at dps digits, (odd, even) as M x M lists (hp/form_s.py dmat_even, driver.dmat_odd)"""
    N = 2 * M
    with mp.workdps(dps):
        odd = [[mp.fsum(sg * mp.mpf(0.5) * (-1) ** (i - jj) * mp.cot((i - jj) * mp.pi / N)
                        for jj, sg in ((j, 1), (j + M, -1)) if jj != i) for j in range(M)] for i in range(M)]
        even = [[mp.fsum(mp.mpf(0.5) * (-1) ** (i - jj) * mp.cot((i - jj) * mp.pi / N)
                         for jj in (j, j + M) if jj != i) for j in range(M)] for i in range(M)]
    return odd, even


def dmat_hp(M):
    """(Do, De) as hp's quad- and octo-double lanes apply them: hi + lo + c, hi + lo the double-double rounding of the
    40-digit sum (driver.dd_from_mp) and c the f64 rounding of the 80-digit remainder (form_s.dmat_corr), summed
    exactly; with the exact matrices at the working precision and the largest difference over the largest entry"""
    v40, v80 = hp_dmat_vals(M, 40), hp_dmat_vals(M, 80)
    ex = hp_dmat_vals(M, mp.mp.dps + 10)
    out, rel = [], 0
    for q in range(2):
        A = np.empty((M, M), dtype=object)
        E = np.empty((M, M), dtype=object)
        for i in range(M):
            for j in range(M):
                with mp.workdps(40):
                    hi = float(v40[q][i][j])
                    lo = float(v40[q][i][j] - mp.mpf(hi))
                with mp.workdps(80):
                    c = float(v80[q][i][j] - mp.mpf(hi) - mp.mpf(lo))
                with mp.workdps(max(mp.mp.dps, 80)):
                    A[i, j] = mp.mpf(hi) + mp.mpf(lo) + mp.mpf(c)
                E[i, j] = +ex[q][i][j]
        rel = max(rel, max(abs(x - y) for x, y in zip(A.flat, E.flat)) / max(abs(y) for y in E.flat))
        out.append((A, E))
    return out[0][0], out[1][0], out[0][1], out[1][1], rel


def hp_de_one(o, om):
    """hp's - omega D_e 1 in the right side of the X_0 equation (form_s.rs horizon_mob): the first call of o.solve in horizon() is the X_0
    solve, (omega D_e - (n - 1) - q_0) X_0 = q_0, and gets q_0 - omega D_e 1 instead, D_e = o.De the matrix applied (its rows sum to its
    own rounding). Asserted: the first matrix has omega D_e off the diagonal, and a vector of length M"""
    real, calls, M = o.solve, [0], o.M
    de1 = [om * mp.fsum(o.De[i, j] for j in range(M)) for i in range(M)]

    def solve(A, b):
        calls[0] += 1
        if calls[0] == 1:
            assert len(b) == M and all(A[i, j] == om * o.De[i, j] for i in range(M) for j in range(M) if i != j),                 "profile: the first solve of horizon() is not the X_0 solve (mobius_mp.py changed?)"
            b = np.array([b[i] - de1[i] for i in range(M)], dtype=object)
        return real(A, b)
    o.solve = solve


def x0_check(o, Q0, om, dps):
    """hp's X_0 row on the series: (omega D_e + kappa) X_0 - (q_0 - omega D_e 1), kappa = -q_0 - (n - 1), q_0 = Q_0^2/2 (the provisional
    U_0 = Q_0/2, V_0 = -Q_0/2 of the series, z_0 = c_0 = 1), D_e = o.De the matrix applied, relative to max |q_0 - omega D_e 1|, against
    the bar 10^-(dps - 15) (the X_0 solve's own rounding, with room for its conditioning). With the term dropped the residual is omega D_e 1,
    1e-58 to 1e-57 relative at M 8 to 48: a run whose bar is not 1000 times below it cannot tell and is reported as not informative"""
    M, n = o.M, o.n
    X0 = o.series["X"][0]
    q0 = [v * v / 2 for v in Q0]
    de1 = [om * mp.fsum(o.De[i, j] for j in range(M)) for i in range(M)]
    rhs = [q0[i] - de1[i] for i in range(M)]
    res = [mp.fsum(om * o.De[i, j] * X0[j] for j in range(M)) - ((n - 1) + q0[i]) * X0[i] - rhs[i] for i in range(M)]
    rel = max(abs(r) for r in res) / max(abs(r) for r in rhs)
    bar = mp.mpf(10) ** (-(dps - 15))
    de1_rel = float(mp.log10(max(abs(v) for v in de1) / max(abs(r) for r in rhs))) if any(de1) else -999.0
    informative = de1_rel > float(mp.log10(bar)) + 3
    return dict(rel=float(mp.log10(rel)) if rel else -999.0, bar=float(mp.log10(bar)), informative=informative, ok=rel <= bar or not informative,
                de1_rel=de1_rel)


def new_series(D, M, a, mh, Dl, mobius_dir, ks, dps, two_pi="exact", dmat="exact", de_one=True):
    """mobius_mp's series object for the state's horizon data, ready for o.horizon(Q0, om): (o, Q0, om). dmat "hp" takes hp's matrices and,
    unless de_one is False (the control), hp's - omega D_e 1 term"""
    mp.mp.dps = dps
    sys.path.insert(0, mobius_dir)
    import mobius_mp

    o = mobius_mp.make(D, M, a, backend="mp", ks=ks)
    if dmat == "hp":
        Do, De, Dox, Dex, rel = dmat_hp(M)
        dev = max(max(abs(x - y) for x, y in zip(o.Do.flat, Dox.flat)),
                  max(abs(x - y) for x, y in zip(o.De.flat, Dex.flat)))
        print("dmat hp: largest relative difference from the exact matrices 1e%.1f; mobius_mp's from the same exact "
              "sums 1e%.1f" % (float(mp.log10(rel)) if rel else -999, float(mp.log10(dev)) if dev else -999),
              flush=True)
        assert 0 < rel < mp.mpf("1e-45") and dev < mp.mpf(10) ** (8 - dps), "dmat hp: remainders or orientation"
        o.Do, o.De = Do, De
    else:
        assert dmat == "exact", "--dmat exact|hp"
    Q0 = np.array([2 * v for v in mh], dtype=object)
    om = two_pi_of(two_pi) / Dl
    if dmat == "hp" and de_one:
        hp_de_one(o, om)
    return o, Q0, om


def profile(path, mobius_dir, ks, dps, hmob=None, dDelta=0, two_pi="exact", dmat="exact", de_one=True, x0=None):
    """(mt, a, lnorms, seconds, Delta, coef) of the state's series. With dmat hp the series' X_0 is checked against hp's equation (x0_check):
    the result goes into the dict x0 if one is given (the caller judges), else a failure raises. de_one=False drops hp's - omega D_e 1 term
    (the control)"""
    mp.mp.dps = dps
    mt, mh, Dl = load_state(path)
    Dl = mp.mpf(Dl) + mp.mpf(dDelta)  # dDelta != 0 moves the horizon data off the converged state
    D, M, a = float(mt["D"]), int(mt["M"]), float(mt.get("hmob", 0.0) if hmob is None else hmob)
    o, Q0, om = new_series(D, M, a, mh, Dl, mobius_dir, ks, dps, two_pi, dmat, de_one)
    t0 = time.time()
    o.horizon(Q0, om)
    if dmat == "hp":
        chk = x0_check(o, Q0, om, dps)
        print("hp's X_0 row (omega D_e + kappa) X_0 = q_0 - omega D_e 1 on the series: residual 1e%.1f relative, bar 1e%.1f, the term %.1f%s"
              % (chk["rel"], chk["bar"], chk["de1_rel"], "" if chk["informative"] else " (not 1000 times above the bar: not judged)") +
              ("" if de_one else "  [the term dropped: the control]"), flush=True)
        if x0 is not None:
            x0.update(chk)
        elif not chk["ok"]:
            raise AssertionError("profile: the series' X_0 does not meet hp's equation (the term - omega D_e 1 missing?)")
    lnorms, coef = {}, {}
    for nm in ("U", "V", "X", "c", "G"):
        coef[nm] = np.array([[mp.nstr(v, dps, strip_zeros=False) for v in o.series[nm][k]] for k in range(ks + 1)])
    for nm in ("U", "V", "X", "c"):
        A = o.series[nm]
        lnorms[nm] = [float(mp.log(mp.sqrt(mp.fsum(v * v for v in A[k])))) if any(A[k]) else -1e9 for k in
                      range(ks + 1)]
    return mt, a, lnorms, time.time() - t0, float(Dl), coef


def selftest_x0(mobius_dir, dps):
    """--x0check: hp's X_0 row and its control on a synthetic horizon state (M 8, D 250, Moebius a 2, 5 orders, no STATE.npz). With hp's
    matrices the series meets hp's equation, with the term dropped it does not (the check fires), with exact matrices the term is below
    the precision and the series meets the equation (hp_de_one is not applied); and the term moves X_0 and every order after it, by about
    1e-58 of the series. Needs dps >= 80: below it the bar is within 1000 of the term"""
    assert dps >= 80, "--x0check: at fewer than 80 digits the term cannot be seen"
    mp.mp.dps = dps
    M, D, a, ks = 8, 250.0, 2.0, 5
    mh = [mp.mpf("0.3") + mp.mpf("0.1") * mp.cos(mp.pi * i / M) for i in range(M)]
    Dl = mp.mpf("1.65")
    ok, runs = True, {}

    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print("%s %s" % ("ok  " if cond else "FAIL", name), flush=True)

    for key, dmat, de1 in (("exact", "exact", True), ("hp+", "hp", True), ("hp-", "hp", False)):
        o, Q0, om = new_series(D, M, a, mh, Dl, mobius_dir, ks, dps, "dd", dmat, de1)
        o.horizon(Q0, om)
        runs[key] = (o, x0_check(o, Q0, om, dps))
        print("  %-5s residual 1e%.1f relative (bar 1e%.1f), the term %.1f" % (key, runs[key][1]["rel"], runs[key][1]["bar"], runs[key][1]["de1_rel"]), flush=True)
    check("exact matrices: the series meets the X_0 equation (D_e 1 is below the precision)", runs["exact"][1]["ok"])
    check("hp's matrices with the term: the series meets hp's X_0 equation to the bar", runs["hp+"][1]["ok"] and runs["hp+"][1]["rel"] < runs["hp+"][1]["bar"])
    check("control: hp's matrices with the term dropped miss it, by the term",
          runs["hp-"][1]["informative"] and not runs["hp-"][1]["ok"] and abs(runs["hp-"][1]["rel"] - runs["hp-"][1]["de1_rel"]) < 1)
    xs = [(runs["hp+"][0].series["X"][k], runs["hp-"][0].series["X"][k]) for k in range(ks + 1)]
    mv = [float(mp.log10(max(abs(u - v) for u, v in zip(x1, x2)) / max(abs(u) for u in x1))) for x1, x2 in xs]
    check("the term moves X_0 by 1e%.1f of itself, and orders 1 to %d by 1e%.1f to 1e%.1f (zero, not a rounding, would be -999)"
          % (mv[0], ks, min(mv[1:]), max(mv[1:])), all(-64 < m < -54 for m in mv))
    print("x0check:", "PASS" if ok else "FAIL")
    return ok


def main():
    o, pos = opts(sys.argv[1:])
    if "planted" in o:
        sys.exit(0 if planted(o.get("mutate") == "planted") else 1)
    if "x0check" in o:
        sys.exit(0 if selftest_x0(o["mobius"], int(o.get("dps", "100"))) else 1)
    path = pos[0]
    ks, dps = int(o.get("ks", "0")), int(o.get("dps", "100"))
    mt0 = json.loads(str(np.load(path, allow_pickle=True)["meta"]))
    n = float(mt0["D"]) - 2
    if ks == 0:
        ks = int(mt0["ks"])
    hm = float(o["hmob"]) if "hmob" in o else None
    tp = o.get("two_pi", "exact")
    x0 = {}
    if "load" in o:
        with open(o["load"]) as f:
            rec0 = json.load(f)
        assert rec0["ks"] == ks and rec0["state"] == path, "load: same state and ks"
        assert hm is None or rec0["a"] == hm, "load: same Moebius a"
        assert rec0.get("two_pi", "exact") == tp, "load: same 2 pi"
        mt, a, ln, sec, Dl, dps = mt0, rec0["a"], rec0["log_norm"], rec0["seconds"], rec0["Delta"], rec0["dps"]
    else:
        mt, a, ln, sec, Dl, coef = profile(path, o["mobius"], ks, dps, hm, two_pi=tp, dmat=o.get("dmat", "exact"),
                                           de_one=o.get("mutate") != "de1", x0=x0)
        if "coef" in o:
            np.savez_compressed(o["coef"], **coef, dps=dps, ks=ks, Delta=str(Dl), a=a, two_pi=tp,
                                dmat=o.get("dmat", "exact"))
    print("state %s D %g M %d a %g ks %d dps %d: %.0f s" % (path, mt["D"], mt["M"], a, ks, dps, sec), flush=True)
    drop, diff, ln2 = None, None, None
    if "dps2" in o:
        _, _, ln2, sec2, _, _ = profile(path, o["mobius"], ks, int(o["dps2"]), hm, two_pi=tp)
        print("  second run at dps %s: %.0f s" % (o["dps2"], sec2), flush=True)
    elif "compare" in o:
        with open(o["compare"]) as f:
            other = json.load(f)
        assert other["ks"] == ks and other["state"] == path and other["dps"] != dps, "compare: same state and ks"
        assert other.get("two_pi", "exact") == tp, "compare: same 2 pi"
        ln2 = other["log_norm"]
        print("  compared with %s (dps %d)" % (o["compare"], other["dps"]), flush=True)
    if ln2 is not None:
        drop, diff = {}, {}
        for nm in ln:
            dd = [abs(ln[nm][k] - ln2[nm][k]) / math.log(10) for k in range(ks + 1)]
            diff[nm] = dd
            drop[nm] = {k for k in range(ks) if max(dd[k], dd[k + 1]) > 1e-3}
    res, ok = judge(ln, n, ks, drop)
    show(res)
    if x0 and not x0["ok"]:
        ok = False
        print("  hp's X_0 row: FAIL (residual 1e%.1f relative, bar 1e%.1f)" % (x0["rel"], x0["bar"]))
    zl = float(mt["nodes"][-1]) ** 2
    tl = (1 - zl) / (1 + a * zl)
    rec = dict(state=path, D=mt["D"], M=mt["M"], a=a, n=n, ks=ks, dps=dps, dps2=o.get("dps2"), two_pi=tp, Delta=Dl,
               t_l=tl, seconds=sec, log_norm=ln, dps_diff_log10=diff, bands=res, x0_row=x0 or None, verdict="PASS" if ok else "FAIL")
    if "out" in o:
        with open(o["out"], "w") as f:
            json.dump(rec, f)
    print("profile:", rec["verdict"])
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
