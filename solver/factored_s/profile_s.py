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
    python3 profile_s.py STATE.npz --mobius DIR [--ks K] [--hmob A] [--two_pi exact|dd] [--dmat exact|hp] [--dps P]
        [--dps2 P2 | --compare OTHER.json] [--load RUN.json] [--out OUT.json] [--coef COEF.npz]

--hmob A forms the series in t = (1 - z)/(1 + A z) instead of the state's own Moebius a (the horizon data do not
depend on a). --two_pi dd forms omega with hp's 2 pi (multidouble's DD::TWO_PI, 9.5e-34 relative from 2 pi, which hp
uses in every lane) instead of 2 pi at the working precision; the converged states solve hp's equations, so a
comparison with their rows needs it. --dmat hp forms the series with hp's d/dtheta matrices as its quad- and
octo-double lanes apply them, hi + lo + c (hp/form_s.py dmat_even, driver.dmat_odd and dmat_corr: the double-double
values of 40-digit sums and their f64 remainders from 80 digits, good to about 2^-159), instead of the exact ones.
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
        elif a.startswith("--") and a[2:] in ("planted",):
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


def profile(path, mobius_dir, ks, dps, hmob=None, dDelta=0, two_pi="exact", dmat="exact"):
    mp.mp.dps = dps
    sys.path.insert(0, mobius_dir)
    import mobius_mp

    mt, mh, Dl = load_state(path)
    Dl = mp.mpf(Dl) + mp.mpf(dDelta)  # dDelta != 0 moves the horizon data off the converged state
    D, M, a = float(mt["D"]), int(mt["M"]), float(mt.get("hmob", 0.0) if hmob is None else hmob)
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
    t0 = time.time()
    o.horizon(Q0, om)
    lnorms, coef = {}, {}
    for nm in ("U", "V", "X", "c", "G"):
        coef[nm] = np.array([[mp.nstr(v, dps, strip_zeros=False) for v in o.series[nm][k]] for k in range(ks + 1)])
    for nm in ("U", "V", "X", "c"):
        A = o.series[nm]
        lnorms[nm] = [float(mp.log(mp.sqrt(mp.fsum(v * v for v in A[k])))) if any(A[k]) else -1e9 for k in
                      range(ks + 1)]
    return mt, a, lnorms, time.time() - t0, float(Dl), coef


def main():
    o, pos = opts(sys.argv[1:])
    if "planted" in o:
        sys.exit(0 if planted(o.get("mutate") == "planted") else 1)
    path = pos[0]
    ks, dps = int(o.get("ks", "0")), int(o.get("dps", "100"))
    mt0 = json.loads(str(np.load(path, allow_pickle=True)["meta"]))
    n = float(mt0["D"]) - 2
    if ks == 0:
        ks = int(mt0["ks"])
    hm = float(o["hmob"]) if "hmob" in o else None
    tp = o.get("two_pi", "exact")
    if "load" in o:
        with open(o["load"]) as f:
            rec0 = json.load(f)
        assert rec0["ks"] == ks and rec0["state"] == path, "load: same state and ks"
        assert hm is None or rec0["a"] == hm, "load: same Moebius a"
        assert rec0.get("two_pi", "exact") == tp, "load: same 2 pi"
        mt, a, ln, sec, Dl, dps = mt0, rec0["a"], rec0["log_norm"], rec0["seconds"], rec0["Delta"], rec0["dps"]
    else:
        mt, a, ln, sec, Dl, coef = profile(path, o["mobius"], ks, dps, hm, two_pi=tp, dmat=o.get("dmat", "exact"))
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
    zl = float(mt["nodes"][-1]) ** 2
    tl = (1 - zl) / (1 + a * zl)
    rec = dict(state=path, D=mt["D"], M=mt["M"], a=a, n=n, ks=ks, dps=dps, dps2=o.get("dps2"), two_pi=tp, Delta=Dl,
               t_l=tl, seconds=sec, log_norm=ln, dps_diff_log10=diff, bands=res, verdict="PASS" if ok else "FAIL")
    if "out" in o:
        with open(o["out"], "w") as f:
            json.dump(rec, f)
    print("profile:", rec["verdict"])
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
