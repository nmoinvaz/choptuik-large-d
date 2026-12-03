#!/usr/bin/env python3
"""Checks of amp_flint_par.py's pick_plateau and of the per-Mf record 'fit_S' (#421).

Fixed before the K 33 rerun (the acceptance of #421; each can fail, see --mutate):

  A1 unit    a residual at or below the floor counts as a plateau: a fit with residual 0 at every Mf gets err = the
             smallest |S(Mf) - S(Mf - 1)|, not inf (the previous pick_plateau, kept here as old_pick, gives inf).
             Controls: a residual above the floor that falls at no Mf still gives inf; random inputs: whenever
             old_pick is finite the new pick is the same tuple (no finite err moves), and when it is inf the new err is
             the smallest step over the pairs at the floor (a second implementation of that rule, in this file).
  A2 store   the JSON of amp_flint_par.py (run here as a subprocess, K 5, J 100, 320 bits, with 1 and 2 processes)
             holds S, the residual and its log2 at every Mf of every fit_info entry; re-picking from them gives that
             entry's Mf, err and residual; the f of every entry is -S/(2 linS) of the stored S at the chosen Mf; the two
             process counts give identical fit_S, fit_info, sigma_err, sigma_str.
  A3 planted fit_phys on y_j that the basis fits exactly (nu 1, k 1, J 160, 1280 bits, amplitude 1e150): the float
             residual underflows to 0.0 at every Mf (the K 45 regime) and old_pick gives inf; the new pick gives a finite
             err equal to the smallest S step (computed here in arb from the returned S), a nonzero one, and every S is
             within 2^-1200 of the planted S relative to its size.
  A3b the same at amplitude 1: the steps underflow as floats (all 0.0), and the pair chosen is the one with the smallest
             step in arb, err stored as 0.0.
  A4 control the same planted basis with a tail of 10 further terms per family that no Mf covers, at 320 bits: the
             residual falls with Mf, S drifts, err is the smallest step over the falling pairs (computed here), at least
             1e-14 relative, not from the floor, and equal to old_pick's.

    python3 plateau_checks.py                       A1, A3, A4 and A2 (about 1 minute); exit 0 iff all hold
    python3 plateau_checks.py --mutate=old          pick_plateau := old_pick: A1 and A3 must fail
    python3 plateau_checks.py --mutate=float_ties   floor pairs compared as floats: A3b must fail
    python3 plateau_checks.py --mutate=loose_floor  floor := +inf: the above-floor control of A1 must fail
    python3 plateau_checks.py --mutate=rotate_S     the stored rows of S rotated by one Mf: A2 must fail
    python3 plateau_checks.py --compare OLD NEW     the K 33 acceptance: every key OLD has, except the timing ones, is
                                                    equal in NEW (json text, so bit for bit), and NEW has fit_S
    python3 plateau_checks.py --compare-prefix OLD NEW   NEW = OLD's command with a smaller K: the K-dependent lists' prefix
                                                    and the orders <= K_new of f and fit_info equal, bit for bit
                                                    (--mutate=prefix_perturb changes one digit of NEW; must fail)
    python3 plateau_checks.py --replay FILE         re-pick every entry of FILE's fit_S with the old and the new rule
                                                    and compare with its fit_info and sigma_err; lists the entries the
                                                    literal rule (floor pairs always eligible) would change
    python3 plateau_checks.py --recompute FILE1 K1FILE   sigma_err of an amp_flint_par.py file whose 1_1 err is inf
                                                    (no fit_S): the stored errs of k >= 3, plus e1 from K1FILE, the
                                                    same run with K = 1 (its fit_S of 1_1)
"""
import json
import math
import os
import random
import subprocess
import sys
import tempfile

import mpmath as mp
from flint import acb, arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import amp_flint_par as A  # noqa: E402

INF = float("inf")
MUTATE = None
FAILS = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'} {name}{(': ' + detail) if detail else ''}")
    if not ok:
        FAILS.append(name)


def old_pick(res):
    """pick_plateau as it was before #421 (3-tuples in, 4-tuple out)"""
    best = None
    for (m0, S0, r0, *_), (m1, S1, r1, *_) in zip(res, res[1:]):
        if not (r1 < r0):
            continue
        d = float(abs((S1[0] if isinstance(S1, tuple) else S1) - (S0[0] if isinstance(S0, tuple) else S0)).mid())
        if best is None or d < best[2]:
            best = (m1, S1, d, r1)
    if best is None:
        m, S, r = res[-1][:3]
        best = (m, S, INF, r)
    return best


def float_ties_pick(res, floor):
    """pick_plateau with the floor pairs compared as floats (the first version of the fix)"""
    r = A.pick_plateau(res, None)
    if r[2] < INF or floor is None:
        return r
    best = None
    for a, b in zip(res, res[1:]):
        if b[3] <= floor:
            d = float(abs(b[1] - a[1]).mid())
            if best is None or d < best[2]:
                best = (b[0], b[1], d, b[2], True)
    return best if best is not None else r


def pick(res, floor):
    if MUTATE == "old":
        return old_pick(res) + (False,)
    if MUTATE == "float_ties":
        return float_ties_pick(res, floor)
    if MUTATE == "loose_floor":
        floor = INF
    return A.pick_plateau(res, floor)


def lg(r):
    return -INF if r == 0 else math.log2(r)


def rows_of(Ss, rs):
    return [(5 + i, S, r, lg(r)) for i, (S, r) in enumerate(zip(Ss, rs))]


def floor_steps(res, floor):
    """second implementation of the fallback: the smallest step over the pairs whose larger-Mf residual is at the floor"""
    ds = [float(abs(b[1] - a[1]).mid()) for a, b in zip(res, res[1:]) if b[3] <= floor]
    return min(ds) if ds else INF


# ---------------------------------------------------------------- A1

def check_unit():
    print("A1 pick_plateau on given residuals")
    ctx.prec = 200
    floor = A.floor_log2(960)
    Ss = [acb(arb("2.5") + arb(10) ** -k, arb("1.5")) for k in range(7)]
    Ss[3] = Ss[2] + acb(arb("1e-30"))                  # one step smaller than the others
    res = rows_of(Ss, [0.0] * 7)
    r = pick(res, floor)
    want = min(float(abs(b[1] - a[1]).mid()) for a, b in zip(res, res[1:]))
    check("r = 0 at every Mf: finite err, the smallest step", r[2] == want and r[2] < INF and r[4] is True,
          f"err {r[2]:.3e}, want {want:.3e}, at_floor {r[4]}")
    check("the previous pick_plateau gives inf there (the control is real)", old_pick(res)[2] == INF)
    res = rows_of(Ss, [1e-30] * 7)
    r = pick(res, floor)
    check("residual 1e-30 (above the floor) at every Mf, not falling: inf", r[2] == INF and r[4] is False,
          f"err {r[2]}")
    res = rows_of(Ss, [10.0 ** -(30 + 2 * i) for i in range(7)])
    r = pick(res, floor)
    o = old_pick(res)
    check("falling residual above the floor: the drift, as before", r[:4] == o and r[2] == min(
        float(abs(b[1] - a[1]).mid()) for a, b in zip(res, res[1:])) and r[4] is False, f"err {r[2]:.3e}")
    rnd = random.Random(421)
    nold = nfloor = ninf = 0
    ok = True
    for _ in range(2000):
        Ss = [acb(arb(rnd.randint(-10 ** 6, 10 ** 6)) / 10 ** 6, arb(rnd.randint(-10 ** 6, 10 ** 6)) / 10 ** 6)
              for _ in range(7)]
        rs = [rnd.choice([0.0, 1e-300, 1e-100, 1e-20, 1e-5, rnd.random()]) for _ in range(7)]
        res = rows_of(Ss, rs)
        fl = rnd.choice([-960 + 20, -50, -1000, 0])
        o = old_pick(res)
        r = A.pick_plateau(res, fl) if MUTATE != "old" else pick(res, fl)
        if o[2] < INF:
            nold += 1
            ok &= r[:4] == o and r[4] is False
        else:
            want = floor_steps(res, fl)
            if want < INF:
                nfloor += 1
                ok &= r[2] == want and r[4] is True
            else:
                ninf += 1
                ok &= r[2] == INF and r[4] is False
    check("2000 random inputs: finite old err unchanged; else floor pairs or inf", ok,
          f"{nold} with a falling pair, {nfloor} from the floor, {ninf} inf")


# ---------------------------------------------------------------- A3, A4 (planted fit_phys)

def plant(p0, nu, k, J, M, nterms, scale_exp, seed):
    """y_j = scale (S + M main-family terms + nterms terms of every other family), written with gamma-function ratios
    (fit_phys builds its columns from lgamma and exp), random small complex coefficients; returns (w, ys, S_true)"""
    ctx.prec = p0
    jlo = 2 * J // 5
    scale = arb(10) ** scale_exp
    w = acb(arb("1.0833333333333333333333333333333333333"))
    g0 = acb(0, nu) * w + acb(1) / 2
    rnd = random.Random(seed)

    def cf():
        return acb(arb(rnd.randint(-9, 9)) / 10, arb(rnd.randint(-9, 9)) / 10) * scale

    S_true = acb(arb("2.5"), arb("-1.25")) * scale
    am = [cf() for _ in range(M)]
    fams = A.phys_families(nu, k)
    fc = {t: [cf() / (m + 1) for m in range(nterms)] for t in fams}
    ys = []
    for j in range(jlo, J + 1):
        y = acb(S_true)
        t = acb(1)
        for m in range(1, M + 1):
            t = t / (j + g0 - m)
            y += am[m - 1] * t
        for tsh in fams:
            gs = g0 + acb(0, tsh) * w
            r = (j + gs).gamma() / (j + g0).gamma()
            for m in range(1, nterms + 1):
                r = r / (j + gs - m)
                y += fc[tsh][m - 1] * r
        ys.append(y)
    return w, ys, S_true, jlo


def fit_planted(p0, nterms, scale_exp, mf=(2, 6)):
    nu, k, J, M = 1, 1, 160, 3
    w, ys, S_true, jlo = plant(p0, nu, k, J, M, nterms, scale_exp, 7)
    res = A.fit_phys(A._ser_rows([[w.mid()]]), nu, k, jlo, J, M, mf[0], mf[1], 1, 3 * p0, 0, ys)
    ctx.prec = p0
    return res, S_true


def check_planted_exact():
    print("A3 planted: y_j exactly in the basis, 1280 bits")
    res, S_true = fit_planted(1280, 2, 150)
    floor = A.floor_log2(1280)
    check("float residual is 0.0 at every Mf (underflow), log2 at the data's floor", all(r[2] == 0.0 for r in res) and
          all(-1300 < r[3] <= floor for r in res), f"log2 {[round(r[3], 1) for r in res]}, floor {floor}")
    check("the previous pick_plateau gives inf", old_pick(res)[2] == INF)
    r = pick(res, floor)
    steps = [abs(b[1] - a[1]).mid() for a, b in zip(res, res[1:])]
    smallest = min(float(s) for s in steps)
    check("finite err = the smallest S step, from the floor", r[2] < INF and r[2] == smallest and r[4] is True,
          f"err {r[2]:.4e}, steps {[f'{float(s):.2e}' for s in steps]}")
    check("err is nonzero (the amplitude 1e150 keeps the step above 5e-324)", r[2] > 0)
    lrel = max(_log2(abs(S - S_true) / abs(S_true)) for _, S, _, _ in res)
    check("every S within 2^-1200 of the planted S, relative", lrel < -1200, f"worst log2 {lrel:.1f}")


def _log2(x):
    return A._log2(x.mid() if hasattr(x, "mid") else x)


def check_planted_underflow():
    print("A3b planted at amplitude 1, 1280 bits: every step underflows as a float")
    res, S_true = fit_planted(1280, 2, 0)
    floor = A.floor_log2(1280)
    steps = [abs(b[1] - a[1]).mid() for a, b in zip(res, res[1:])]
    check("the float steps are all 0.0 and the arb steps differ", all(float(s) == 0.0 for s in steps) and
          len(set(s.str(10, radius=False) for s in steps)) == len(steps))
    r = pick(res, floor)
    j = min(range(len(steps)), key=lambda i: steps[i])
    check("the pair chosen is the one with the smallest arb step, err stored as 0.0", r[0] == res[j + 1][0] and
          r[2] == 0.0 and r[4] is True, f"Mf {r[0]}, smallest step at Mf {res[j + 1][0]} "
                                         f"({steps[j].str(3, radius=False)})")
    ctx.prec = 1500                  # steps shrinking with Mf: the smallest is the last pair, not the first of the ties
    Ss = [acb(arb(1) + arb(7 - i) * arb(10) ** -400 * arb(i + 1), arb(1)) for i in range(7)]
    steps = [abs(b - a).mid() for a, b in zip(Ss, Ss[1:])]
    res = rows_of(Ss, [0.0] * 7)
    r = pick(res, floor)
    j = min(range(len(steps)), key=lambda i: steps[i])
    check("steps 1e-400 apart, decreasing: the last pair is chosen, not the first of the float ties",
          all(float(s) == 0.0 for s in steps) and j != 0 and r[0] == res[j + 1][0],
          f"smallest at pair {j}, chosen Mf {r[0]} (pair {r[0] - res[1][0]})")


def check_control_drift():
    print("A4 control: a tail no Mf covers, 320 bits")
    res, S_true = fit_planted(320, 10, 0)
    floor = A.floor_log2(320)
    falling = all(b[2] < a[2] for a, b in zip(res, res[1:]))
    check("residual falls with Mf and stays above the floor", falling and all(r[3] > floor for r in res),
          f"log2 {[round(r[3], 1) for r in res]}, floor {floor}")
    steps = [float(abs(b[1] - a[1]).mid()) for a, b in zip(res, res[1:])]
    r = pick(res, floor)
    check("err = the smallest step = the drift, not from the floor", r[2] == min(steps) and r[4] is False,
          f"err {r[2]:.3e}, steps {[f'{s:.2e}' for s in steps]}")
    check("err is at least 1e-14 relative", r[2] >= 1e-14 * float(abs(S_true).mid()))
    check("same as the previous pick_plateau", r[:4] == old_pick(res))
    prev = [x for x in res if x[0] == r[0] - 1][0][1]       # the step is the error of the S of Mf - 1
    e_prev, e_this = float(abs(prev - S_true).mid()), float(abs(r[1] - S_true).mid())
    check("err is the size of the error of S(Mf - 1) and bounds that of S(Mf)", 0.5 < e_prev / r[2] < 2 and e_this < r[2],
          f"|S(Mf-1) - S_true| {e_prev:.3e}, |S(Mf) - S_true| {e_this:.3e}")


# ---------------------------------------------------------------- A2 (the JSON)

def rows_from_json(rows):
    out = []
    for m, re_, im, r, lr in rows:
        ctx.prec = int((max(len(re_), len(im)) + 5) * 3.33) + 30
        out.append((m, acb(arb(re_), arb(im)), r, lr))
    return out


def run_amp(procs, tmp, K=5, J=100, prec=320, mf="4:6"):
    out = os.path.join(tmp, f"p{procs}.json")
    cmd = [sys.executable, os.path.join(HERE, "amp_flint_par.py"), "1.10", str(K), str(J), str(prec), "--procs", str(procs),
           "--fit", "phys", "--mf", mf, "--out", out, "--allow_unraw"]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    r = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=tmp)
    if r.returncode:
        print(r.stdout[-2000:], r.stderr[-2000:])
        raise SystemExit(f"amp_flint_par.py exit {r.returncode}")
    return json.load(open(out))


def f_from(S, nu, wf):
    mp.mp.dps = 60
    w = mp.mpf(wf) * 2 * mp.pi / mp.mpf("1.64389375")
    s = mp.mpc(0, nu) * w
    linS = mp.rgamma((1 + s) / 2) * mp.rgamma((2 + s) / 2)
    return -S / (2 * linS)


def check_store():
    print("A2 the JSON of amp_flint_par.py: K 5, J 100, 320 bits, Mf 4:6, 1 and 2 processes")
    with tempfile.TemporaryDirectory() as tmp:
        recs = {p: run_amp(p, tmp) for p in (1, 2)}
    rec = recs[1]
    check("keys fit_S, fit_floor_log2, fit_at_floor present", all(k in rec for k in ("fit_S", "fit_floor_log2",
                                                                                      "fit_at_floor")))
    check("fit_S has the keys of fit_info, each with Mf 4, 5, 6",
          set(rec["fit_S"]) == set(rec["fit_info"]) and all([row[0] for row in v] == [4, 5, 6]
                                                              for v in rec["fit_S"].values()),
          f"{len(rec['fit_S'])} entries")
    bad_pick, bad_f, n = [], [], 0
    mp.mp.dps = 60
    for key, rows in rec["fit_S"].items():
        n += 1
        if MUTATE == "rotate_S":                            # a storage bug: S of the next Mf under this Mf's label
            Sr = [row[1:3] for row in rows]
            rows = [[row[0], *sv, row[3], row[4]] for row, sv in zip(rows, Sr[1:] + Sr[:1])]
        res = rows_from_json(rows)
        fl = rec["fit_floor_log2"]
        got = A.pick_plateau(res, fl)
        Mf, err, rel = rec["fit_info"][key]
        if not (got[0] == Mf and got[3] == rel and (got[2] == err or abs(got[2] - err) <= 1e-12 * err)):
            bad_pick.append((key, got[0], got[2], Mf, err))
        S = [x for x in res if x[0] == Mf][0][1]
        nu = int(key.split("_")[1])
        fx = f_from(mp.mpc(str(S.real.mid().str(40, radius=False)), str(S.imag.mid().str(40, radius=False))), nu, rec["wf"])
        fs = rec["f"].get(key)
        if fs is not None and abs(mp.mpc(*fs) - fx) > 1e-12 * abs(fx):
            bad_f.append(key)
    check("re-picking from fit_S gives every entry's Mf, residual and err", not bad_pick, f"{n} entries, bad {bad_pick[:3]}")
    check("f of every entry = -S/(2 linS) of the stored S at the chosen Mf", not bad_f, f"bad {bad_f[:5]}")
    same = all(json.dumps(recs[1][k]) == json.dumps(recs[2][k]) for k in ("fit_S", "fit_info", "sigma_err", "sigma_str", "f"))
    check("1 and 2 processes give identical fit_S, fit_info, sigma_err, sigma_str, f", same)


# ---------------------------------------------------------------- file modes

TIMING = {"seconds", "timing", "order_times", "procs"}


def compare(old_fn, new_fn):
    a, b = json.load(open(old_fn)), json.load(open(new_fn))
    diff = [k for k in a if k not in TIMING and json.dumps(a[k]) != json.dumps(b.get(k))]
    new_keys = sorted(set(b) - set(a))
    print(f"compare {old_fn} -> {new_fn}")
    check("every key of OLD except seconds, timing, order_times, procs is equal in NEW (json text)", not diff,
          f"differ: {diff}")
    check("NEW has fit_S, fit_floor_log2, fit_at_floor", {"fit_S", "fit_floor_log2", "fit_at_floor"} <= set(new_keys),
          f"new keys {new_keys}")
    print(f"  fit_at_floor in NEW: {b.get('fit_at_floor')}")
    print(f"  seconds: OLD {a.get('seconds')} NEW {b.get('seconds')}")
    return not FAILS


def compare_prefix(old_fn, new_fn):
    """NEW is the same run with a smaller K: orders 1..K_new do not depend on K, so the prefix of every K-dependent list
    and the keys of orders <= K_new must be equal to OLD's, json text, bit for bit"""
    a, b = json.load(open(old_fn)), json.load(open(new_fn))
    Kn = b["K"]
    n = (Kn + 1) // 2
    print(f"compare-prefix {old_fn} (K {a['K']}) -> {new_fn} (K {Kn}): orders 1..{Kn}, sigma_0..sigma_{n - 1}")
    same = [k for k in ("wf", "J", "prec", "fit", "mf", "fit_step", "phys_prec") if a[k] != b[k]]
    check("same wf, J, prec, fit, mf, fit_step, phys_prec", not same, f"differ: {same}")
    if MUTATE == "prefix_perturb":                   # one digit of the last sigma_str of NEW changed
        z = b["sigma_str"][n - 1][0]
        b["sigma_str"][n - 1][0] = z[:-1] + str((int(z[-1]) + 1) % 10) if z[-1].isdigit() else z
    for k in ("sigma_str", "sigma", "sigma_err", "sigma_rad"):
        check(f"{k}[:{n}] equal", json.dumps(a[k][:n]) == json.dumps(b[k][:n]),
              "" if json.dumps(a[k][:n]) == json.dumps(b[k][:n]) else
              f"first difference at {[i for i in range(n) if a[k][i] != b[k][i]][:3]}")
    kmax = lambda key: int(key.split("_")[0])
    for k in ("f", "fit_info"):
        ka = {x: v for x, v in a[k].items() if kmax(x) <= Kn}
        ok = set(ka) == set(b[k]) and json.dumps(ka, sort_keys=True) == json.dumps(b[k], sort_keys=True)
        check(f"{k}: the {len(ka)} entries of orders <= {Kn} equal", ok,
              "" if ok else f"differ: {[x for x in ka if ka[x] != b[k].get(x)][:5]}")
    # fit_S of NEW re-picks to the fit_info that equals OLD's
    bad = []
    for key, rows in b["fit_S"].items():
        got = A.pick_plateau(rows_from_json(rows), b["fit_floor_log2"])
        Mf, err, rel = a["fit_info"][key]
        if not (got[0] == Mf and got[3] == rel and abs(got[2] - err) <= 1e-12 * err):
            bad.append(key)
    check("fit_S of NEW re-picks to OLD's fit_info entries", not bad, f"bad {bad[:5]}; fit_at_floor {b['fit_at_floor']}")
    print(f"  seconds: OLD {a.get('seconds')} (K {a['K']}) NEW {b.get('seconds')} (K {Kn})")
    return not FAILS


def replay(fn):
    r = json.load(open(fn))
    fl = r["fit_floor_log2"]
    print(f"replay {fn}: K {r['K']}, J {r['J']}, {r['prec']} bits, floor log2 {fl}")
    bad_new, bad_old, changed, n = [], [], [], 0
    for key, rows in r["fit_S"].items():
        n += 1
        res = rows_from_json(rows)
        o = old_pick(res)
        new = A.pick_plateau(res, fl)
        Mf, err, rel = r["fit_info"][key]
        if not (new[0] == Mf and new[3] == rel and (new[2] == err or abs(new[2] - err) <= 1e-12 * err)):
            bad_new.append(key)
        if o[2] < INF and not (o[:2] == new[:2] and o[2] == new[2]):          # the fallback must not touch a finite err
            bad_old.append(key)
        # the literal rule: a pair counts when r1 < r0 or r1 is at the floor
        best = None
        for a, b in zip(res, res[1:]):
            if b[2] < a[2] or b[3] <= fl:
                d = float(abs(b[1] - a[1]).mid())
                if best is None or d < best[2]:
                    best = (b[0], b[1], d)
        if best is not None and (best[0] != Mf or best[2] != err):
            changed.append((key, Mf, err, best[0], best[2]))
    check("re-picking from fit_S (the new rule) gives every entry's fit_info", not bad_new, f"{n} entries, bad {bad_new[:5]}")
    check("where the old rule is finite, the new pick is the same", not bad_old, f"bad {bad_old[:5]}")
    print(f"  fit_at_floor (err from pairs at the floor): {len(r['fit_at_floor'])} entries {r['fit_at_floor'][:12]}")
    print(f"  entries whose err the literal rule (floor pairs always eligible) would change: {len(changed)} of {n}")
    for c in changed[:12]:
        print(f"    {c[0]}: stored Mf {c[1]} err {c[2]:.3e} -> Mf {c[3]} err {c[4]:.3e}")
    # sigma_err recomputed from the stored multipliers
    S = {}
    for key, rows in r["fit_S"].items():
        k, nu = key.split("_")
        if nu == "1":
            S[int(k)] = [x for x in rows_from_json(rows) if x[0] == r["fit_info"][key][0]][0][1]
    a1 = float(abs(S[1]).mid())
    e1 = r["fit_info"]["1_1"][1]
    bad = 0
    for n_, z in enumerate(r["sigma_err"]):
        sig = float((abs(S[2 * n_ + 1]) / abs(S[1])).mid())
        want = r["fit_info"][f"{2 * n_ + 1}_1"][1] / a1 + sig * e1 / a1
        bad += not (z == want or abs(z - want) <= 1e-12 * abs(want))
    check("sigma_err recomputed from fit_info and the stored S_1 (relative 1e-12)", bad == 0,
          f"{len(r['sigma_err']) - bad} of {len(r['sigma_err'])} equal")
    return not FAILS


def recompute(fn, fn1):
    r, r1 = json.load(open(fn)), json.load(open(fn1))
    assert r["wf"] == r1["wf"] and r["J"] == r1["J"] and r["prec"] == r1["prec"] and r["mf"] == r1["mf"], \
        "the K = 1 file must be the same run's parameters"
    rows = rows_from_json(r1["fit_S"]["1_1"])
    fl = r1["fit_floor_log2"]
    o = old_pick(rows)
    new = A.pick_plateau(rows, fl)
    print(f"{fn}: 1_1 stored {r['fit_info']['1_1']}; K = 1 rerun, old rule: Mf {o[0]} err {o[2]} resid {o[3]}; "
          f"new rule: Mf {new[0]} err {new[2]:.4e} at_floor {new[4]}")
    steps = [abs(b[1] - a[1]).mid() for a, b in zip(rows, rows[1:])]
    print("  steps |S(Mf) - S(Mf-1)|: " + ", ".join(s.str(4, radius=False) for s in steps))
    same = (o[0] == r["fit_info"]["1_1"][0] and o[3] == r["fit_info"]["1_1"][2] and o[2] == r["fit_info"]["1_1"][1])
    check("the K = 1 rerun's 1_1, old rule, equals the stored fit_info entry", same)
    S1 = [x for x in rows if x[0] == new[0]][0][1]
    a1 = float(abs(S1).mid())
    e1 = new[2]
    e1_log10 = float((min(steps).log() / arb(10).log()).mid())
    print(f"  S_1^(1) = {S1.real.mid().str(15, radius=False)} {S1.imag.mid().str(15, radius=False)}j, a1 = {a1:.15g}; "
          f"e1 = {e1:.4e} as a float (smallest step 10^{e1_log10:.1f})")
    ctx.prec = 100
    out = []
    for n_, (sr, si) in enumerate(r["sigma_str"]):
        mp.mp.dps = 40
        sig = abs(mp.mpc(sr, si))
        step = r["fit_info"][f"{2 * n_ + 1}_1"][1] if n_ else e1
        out.append(step / a1 + float(sig) * e1 / a1)
    print("  sigma_err (new) = err(S_1^(2n+1)) / a1 + |sigma_n| e1 / a1, n = 0..:")
    print("  " + " ".join(f"{x:.3e}" for x in out))
    st = r["sigma_err"]
    if all(x == INF for x in st):
        print(f"  stored sigma_err: all inf; top-order sigma_err / |sigma| = "
              f"{out[-1] / float(abs(mp.mpc(*r['sigma_str'][-1]))):.3e}")
    else:
        worst = max(abs(x - y) / y for x, y in zip(out, st))
        check("the recomputed sigma_err equals the stored finite sigma_err (relative 1e-12)", worst <= 1e-12,
              f"worst relative difference {worst:.2e}")
    return not FAILS


def main(argv):
    global MUTATE
    for a in list(argv):
        if a.startswith("--mutate="):
            MUTATE = a.split("=", 1)[1]
            argv.remove(a)
    if "--compare" in argv:
        i = argv.index("--compare")
        ok = compare(argv[i + 1], argv[i + 2])
    elif "--compare-prefix" in argv:
        i = argv.index("--compare-prefix")
        ok = compare_prefix(argv[i + 1], argv[i + 2])
    elif "--replay" in argv:
        ok = replay(argv[argv.index("--replay") + 1])
    elif "--recompute" in argv:
        i = argv.index("--recompute")
        ok = recompute(argv[i + 1], argv[i + 2])
    else:
        check_unit()
        check_planted_exact()
        check_planted_underflow()
        check_control_drift()
        check_store()
        ok = not FAILS
    print("ALL HOLD" if ok else f"FAILED: {FAILS}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
