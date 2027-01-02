#!/usr/bin/env python3
"""The tail's own factor tau(omega, alpha^2) of notes/LADDER_LAW.md, from solves with omega and the shape held (#1326).

At a held omega and a shape number k with alpha^2 = (1 - k)/(1 + k) the center's series is solved with its harmonics
|m| >= 3 of the power J + 1 at zero.  Its first harmonic g at a power j + 1 <= J + 1 is the tail's part (`late`) times
the tail's own factor tau, times what the linear equations give over the tail's part at the same power.  So

    ln tau = ln[unmixed(g_j) / late_j(k, A)] - ln[A_z linear_g_j / late_j(z, S)],

late_j(k, X) the tail's part with e^X inside its integral, A(S) the mode factor of the solved center (`mode_factor` of
sqrtlaw.py, notes/SQRTLAW.md; no fitted number), z a shape with A_z = 1e-3 omega, where the equations are linear and A
is S.  No number of any solution enters.  One solve gives a reading at each power, each at its own S.

    chain OUT W J M A2,A2,... --exe=FILE [--a=SCALE | --size=75] [--tol=1e-10] [--threads=1] [--from=STATE] [--dw=1]
        solves up from small A to each alpha^2 in turn; appends every third power's reading to OUT/read_wW_JJ_MM.csv
        and keeps each converged state in OUT/wW_aA2_JJ_MM.txt.gz with its g in OUT/states.csv.  LADDER_NUM and
        LADDER_WORDS choose the solver's words.  --from starts at the first alpha^2 from a kept state of another omega,
        J, M or scale, moving there in steps of --dw in omega; g is far smaller at high shapes than at small A, so this
        reaches shapes that a start from small A cannot pay for
    read STATES [--name=read]
        the readings of the kept states once more from OUT/states.csv, with no solve
    table READ.csv ...
        one value for each omega, alpha^2, J, M and scale: the mean of ln tau fitted with its swing of period
        pi/omega in ln S over the two periods at the smallest S; spread is the largest change under the other forms of
        the fit.  Beside it ln tau with the near part K e^size taken off, that part's share, and ln R = ln tau - ln F0:
        data/tailfac.csv.  best = 1 marks the row that stands for its omega and shape, err_ln_far its error (`judge`)
    series [--md=DIR]
        ln tau = alpha^2 rho + alpha^4 rho_2 + alpha^6 rho_3 from the shapes up to 0.25 (0.08 at omega 28), with rho also left free as the
        check: data/tailfac_series.csv
    family STATES.csv ...  the center of every state named -> data/tailfac_family.csv; `table` leaves out those off
        the family
    form [--md=DIR] [--mutate=conj]  the forms of rho_2(omega), fitted up to omega 20, the larger omega predicted ->
        data/tailfac_form.csv; exit 1 if the power law at the theory's speed misses a blind value
    check [--md=DIR] [--mutate=alpha|near|family|agree|onej]
        the series fit on a made-up series, and the near part's angle at three solutions
    ahead OMEGA A2 [--md=DIR]
        ln tau at a shape above the table's, carried there from its shapes from 0.8 on: data/tailfac_ahead.csv
    tangent OMEGA A2
        what the tangent reading at a solution leaves out when it holds both parts: data/tailfac_tangent.csv
    nearfit OMEGA A2 [--from-shape=0.8,0.86,0.88] [--mutate=none]
        K and the far part at A2 from the held readings near it, with no number taken at a solution:
        its rows of data/tailfac_nearfit.csv; exit 1 past the bar.  --mutate=none leaves the near part out
    balance [--n=10,15,24,33,45,60] [--tau=table|one] [--drop=OMEGA] [--mutate=label]
        the periods from the balance ln tau - ln K = size, cond/2 = n - 5/4 + arg tau / 2 pi (K a quarter turn back),
        with ln|K| = 1.5 ln omega + 2.10 - 9.98/omega or 2 ln omega + 0.19 - 23.3/omega^2, tau from data/tailfac.csv and no
        number taken at a solution; compared with data/ladder_law_states.csv: data/tailfac_balance.csv.  --tau=one leaves
        tau out, --drop leaves one omega of the table out, --mutate=label takes n - 1/4 for n - 5/4
"""

import csv
import gzip
import os
import shutil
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

import ladder_climb as lc  # noqa: E402
import ladder_law as law  # noqa: E402
import ladder_law_tail as tail  # noqa: E402

HEAD = "omega alpha2 k J M a A power S S_over_S0 ln_abs_g re_ln_tau im_ln_tau re_lin im_lin re_A im_A size_condition".split()
STEP = 3
FLOOR = 25  # ln|g| below which a power's first harmonic is no longer the tail's part alone
CUT = 0.8  # the part of A(S)'s finite range that is used; beyond it A - S goes on as a straight line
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


def mode_of(path):
    """A(S) of the solved center in a kept state: real S in units of S0 and complex A, nan where its series fails.  This is
    the loop of `mode_factor` of sqrtlaw.py, with its own functions, on a grid that reaches 3 S0 in place of 1.45 S0"""
    import warnings

    from scipy.integrate import cumulative_simpson

    sys.path.append(os.path.join(HERE, "..", "proof"))
    import sqrtlaw

    with tempfile.NamedTemporaryFile("wb", suffix=".txt", delete=False) as o, gzip.open(path, "rb") as f:
        shutil.copyfileobj(f, o)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a, w, Y, c = sqrtlaw.series(o.name)
        os.remove(o.name)
        k = law.brentq(lambda k: law.power(k) - (Y[0] ** 2).mean() / 4 / w**2, 1e-4, 1 - 1e-9)
        C0, S0 = sqrtlaw.closed(k)
        flip = lambda f: f[(-np.arange(sqrtlaw.N)) % sqrtlaw.N]
        exact = lambda S: flip((2 * S / w**2 / (2 * S / w**2 + a)) ** np.arange(len(c)) @ c)
        length, rg, m1, h, I = sqrtlaw.transport(exact, S0 * 1e-3)
        s = np.linspace(0.008, float(OPT.get("top", 3)), int(OPT.get("points", 375)))
        C, C2, fac, Is, m1s = [], [], [], [], []
        for S in s * S0:
            hs = h(S)
            C.append(length(S))
            C2.append(C0(S).mean())
            fac.append(np.exp(-w * flip(rg(S)) - tail.swing(k, w, S) - flip(hs)).mean())
            Is.append(I(S))
            m1s.append(m1(S))
        C, C2, fac, Is, m1s = map(np.array, (C, C2, fac, Is, m1s))
        S = s * S0
        cum = lambda f: cumulative_simpson(f, x=S, initial=0) + f[0] * S[0]
        real = 2 * np.log(C) + np.log(np.abs(fac)) - cum(Is.real) - w * cum(m1s.real) + w**2 * cum((C**2 - C2**2) / (4 * S**2))
        A = real + 1j * (np.unwrap(np.angle(fac)) - cum(Is.imag))
    return s, A


def late_with(k, w, a, j, factor, N=6000):
    """`late` of ladder_law_tail.py for one power with e^factor(S) inside its integral, so that the factor is averaged
    over the same complex saddle as the tail's part"""
    B = tail.action(float(k))[0]
    x = np.linspace(-14, 9, N)
    S = w * w * a * np.exp(x) / 2
    q = tail.jump(k, w, S) - np.log1p(np.exp(x))
    p = np.where(2 * B * S > 0.45 * w, -1e9, q + (j + 1) * np.log1p(np.exp(-x)))
    keep = p.real > p.real.max() - 30
    f = factor(S[keep])
    total = p[keep] + f
    m = total.real.max()
    return np.log(np.trapezoid(np.exp(total - m), x[keep])) + m


def readings(w, k, a, Y0_first, g, mode):
    """rows (power, S, S/S0, ln|g|, ln tau, the same with the linear equations' factor alone, A at S) at the powers
    j + 1 = J + 1, J - 2, ... above e^FLOOR that read S below 2.5 S0.  Y0_first is the first harmonic of the powers 0..J,
    g that of the power J + 1."""
    J = len(Y0_first) - 1
    first = np.r_[Y0_first[:, 0], g]
    js = np.array([j for j in range(J, 40, -STEP) if abs(first[j + 1]) > np.exp(FLOOR)])
    S0 = tail.action(k)[1]
    S = tail.late(k, w, a, js, at=True, top=3 * S0)[1]
    ok = S < 2.5 * S0
    js, S = js[ok], S[ok]
    z = law.brentq(lambda k: law.power(k) - ZERO**2 / 2, 1e-4, 0.99999999999)
    own, linear_own = tail.late(k, w, a, js), tail.late(z, w, a, js)
    lin = linear_all(w, a, J)
    s, A = mode
    good = np.isfinite(A)
    top = np.argmin(good) if not good.all() else len(A)
    end = max(int(float(OPT.get("cut", CUT)) * top), 3)
    at, rest = np.r_[0, S0 * s[:end]], np.r_[0, A[:end] - S0 * s[:end]]
    slope = (rest[-1] - rest[-2]) / (at[-1] - at[-2])

    def factor(x):
        inside = np.interp(x, at, rest.real) + 1j * np.interp(x, at, rest.imag)
        return x + np.where(x > at[-1], rest[-1] + slope * (x - at[-1]), inside)

    turn_free = lambda t: t.real + 1j * ((t.imag + np.pi) % (2 * np.pi) - np.pi)
    out = []
    for i, j in enumerate(js):
        row = np.zeros(Y0_first.shape[1], complex)
        row[:] = Y0_first[j + 1] if j < J else 0
        row[0] = first[j + 1]
        u = np.log(tail.unmixed(row, k, w, S[i]))
        linear = np.log(ZERO * w * lin[j + 1])
        with_A = late_with(k, w, a, j, factor)
        if S[i] > at[-1]:
            continue
        t = u - with_A - (linear - late_with(z, w, a, j, lambda x: x + 0j))
        plain = u - own[i] - (linear - linear_own[i])
        out.append((int(j) + 1, float(S[i]), float(S[i] / S0), float(np.log(abs(first[j + 1]))), complex(turn_free(t)),
                    complex(turn_free(plain)), complex(factor(S[i]))))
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
    rows = readings(w, k, a, Y, g, mode_of(state_name(out, w, alpha2, J, M)))
    size = tail.conditions(k, w)[1]
    A = abs(Y[0, 0])
    append(
        f"{out}/{OPT.get('name', 'read')}_w{w}_J{J}_M{M}.csv",
        HEAD,
        [
            [w, alpha2, f"{k:.8f}", J, M, f"{a:.8f}", f"{A:.8f}", power, f"{s:.6f}", f"{ss:.6f}", f"{lg:.4f}"]
            + [f"{q:.6f}" for z in (t, plain, mode) for q in (z.real, z.imag)]
            + [f"{size:.4f}"]
            for power, s, ss, lg, t, plain, mode in rows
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
        print(alpha2, J, M, flush=True)


def window(omega, S, t):
    """the reading's mean.  ln tau read at S swings with period pi / omega in ln S, and the more the higher the shape,
    so a mean and that swing with its second harmonic are fitted to the readings of the two periods at the smallest S.  Returns the mean, its spread (the
    largest change when the second harmonic is left out or a straight slope is let in; with under 6 readings their own
    scatter about the plain mean), the periods the readings span, their number and the ends in S"""
    near = S <= S.min() * np.exp(2 * np.pi / omega)  # two periods: far above, the center's truncated series fails
    S, t = S[near], t[near]
    x = np.log(S)
    span = float(np.ptp(x) * omega / np.pi)
    fits = []
    for harmonics, slope in ((2, False), (1, False), (1, True)):
        cols = [np.ones_like(x)] + [f(2 * omega * m * x) for m in range(1, harmonics + 1) for f in (np.cos, np.sin)]
        cols += [x - x.mean()] if slope else []
        if len(x) >= len(cols) + 1:
            fits.append(solve_rows(np.array(cols).T, t)[0])
    if fits:
        v, spread = fits[0], max([abs(f - fits[0]) for f in fits[1:]], default=0)
    else:
        v, spread = t.mean(), t.std()
    return v, float(spread), span, len(x), float(S.min()), float(S.max())


def ln_F0(alpha2):
    """the order-one amplitude of a disturbance on the closed form's center from S = 0 to infinity (`tailfac_f0.py`),
    without the center's own 1/omega^2 change; ln R = ln tau - ln F0, and the imaginary parts are equal"""
    import tailfac_f0 as f0

    x, weight = np.polynomial.legendre.leggauss(60)
    u = (x + 1) / 2
    B = f0.Bx(alpha2)
    S = -np.log(1 - u) / (4 * B) + 1e-9
    m = f0.extra(alpha2, S)[0]
    return float(1.5 * np.log(2 * B) + np.sum(weight / 2 / (1 - u) / (4 * B) * (m.real + 2 * B)))


def near_part(omega, k, turn, mutate=""):
    """the near part as it stands in a reading, K e^(size condition + i pi phase condition), with ln|K| = 1.5 ln omega +
    2.320 - 9.47 / omega and the angle of K `turn` turns: the size fitted at solutions, used only to take this part off"""
    phase, size = tail.conditions(k, omega)
    z = np.exp(1.5 * np.log(omega) + 2.320 - 9.47 / omega + size + 1j * (2 * np.pi * turn + np.pi * phase))
    return -z if mutate == "near" else z


NEAR_TURN, NEAR_OTHER = -0.25, -0.229  # the held readings' angle (`nearfit`), and the tangent readings' one
NEAR_FROM = 0.5  # below this shape the size condition turns positive and this form of the near part does not hold


def far_part(omega, alpha2, v):
    """(ln tau without the near part, the near part's share of the reading, how far the other angle of K moves it)"""
    if alpha2 < NEAR_FROM:
        return v, 0.0, 0.0
    k = shape_k(alpha2)
    share = [near_part(omega, k, turn) / np.exp(v) for turn in (NEAR_TURN, NEAR_OTHER)]
    one, other = (v + np.log(1 - q) for q in share)
    return one, float(abs(share[0])), float(abs(one - other))


# solution: the angle of its tau in turns, as read at the solutions before any of these solves
SOLVED_ANGLE = {8: 0.02, 16: -0.07, 75: -0.345}


def near_check(mutate):
    """at a solution the reading is zero, so there tau = -(near part): its angle must be the solution's"""
    stored = {int(r["solution"]): r for r in csv.DictReader(open(f"{HERE}/data/ladder_law_states.csv"))}
    bad = False
    for n, turns in SOLVED_ANGLE.items():
        t = -near_part(float(stored[n]["omega"]), float(stored[n]["k"]), NEAR_TURN, mutate)
        miss = (np.angle(t) / 2 / np.pi - turns + 0.5) % 1 - 0.5
        bad |= abs(miss) > 0.05
        print(f"near part: solution {n} angle {np.angle(t) / 2 / np.pi:+.3f} turns for {turns:+.3f}: "
              f"{'PASS' if abs(miss) <= 0.05 else 'FAIL'}")
    return bad


def table(paths):
    G, bad = {}, off_family()
    for path in paths:
        H = {}
        for r in csv.DictReader(open(path)):
            key = float(r["omega"]), float(r["alpha2"]), int(r["J"]), int(r["M"]), float(r["a"])
            H.setdefault(key, {})[int(r["power"])] = r
        for key, rows in H.items():
            top = float(rows[max(rows)]["ln_abs_g"])
            # the top power is g itself, so its size names the state the readings come from
            if not any(key[:4] == q[:4] and abs(top - q[4]) < 0.02 for q in bad):
                G.setdefault(key, {}).update(rows)
    out = []
    for key, rows in sorted(G.items()):
        omega, alpha2, J, M, a = key
        rows = list(rows.values())
        S = np.array([float(r["S"]) for r in rows])
        t = np.array([complex(float(r["re_ln_tau"]), float(r["im_ln_tau"])) for r in rows])
        t = t.real + 1j * np.unwrap(t.imag[np.argsort(S)])[np.argsort(np.argsort(S))]
        v, spread, span, n, lo, hi = window(omega, S, t)
        S0 = tail.action(shape_k(alpha2))[1]
        F0 = ln_F0(alpha2)
        far, share, turned = far_part(omega, alpha2, v)
        out.append([omega, alpha2, J, M, a, f"{lo:.5f}", f"{hi:.5f}", f"{lo / S0:.3f}", f"{span:.2f}", n, f"{v.real:.5f}",
                    f"{v.imag:.5f}", f"{spread:.5f}", f"{share:.1e}", f"{far.real:.5f}", f"{far.imag:.5f}", f"{turned:.5f}",
                    f"{F0:.5f}", f"{far.real - F0:.5f}", rows[0]["size_condition"]])
        print(*out[-1])
    head = "omega alpha2 J M a S_from S_to S_over_S0_from periods points re_ln_tau im_ln_tau spread near_share re_ln_far im_ln_far near_turn_effect ln_F0 re_ln_R size_condition".split()
    rows = judge([dict(zip(head, map(str, r))) for r in out])
    head += ["best", "err_ln_far", "runs"]
    with open(f"{HERE}/data/tailfac.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, head, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


FAMILY_FROM, FAMILY_RATIO, FAMILY_PHASE = 0.45, 0.03, 0.08  # alpha^2 checked, and how far a state may lie
FAMILY_REF = 7.962646  # the omega whose states give |Y_(0,1) / Y_(0,0)| over the shapes


def in_family(alpha2, ratio, phase, ref, tol=FAMILY_RATIO):
    """whether the center of a state lies on the curve of the states at FAMILY_REF: its size of the second odd harmonic
    at this shape, and the phase of Y_(0,1) / Y_(0,0)^3, which is -pi"""
    a2, y = ref
    turn = abs((phase + 2 * np.pi) % (2 * np.pi) - np.pi)
    return alpha2 < FAMILY_FROM or (abs(ratio / np.interp(alpha2, a2, y) - 1) <= tol and turn <= FAMILY_PHASE)


def family(paths):
    """data/tailfac_family.csv: the center of each state the states*.csv files name.  At omega 11.4 and above a long
    step in alpha^2 or omega converges to roots off this curve"""
    rows = []
    for path in paths:
        folder = os.path.dirname(path)
        for q in csv.DictReader(open(path)):
            state = state_name(folder, float(q["omega"]), float(q["alpha2"]), int(q["J"]), int(q["M"]))
            if not os.path.exists(state):
                continue
            with tempfile.TemporaryDirectory() as tmp:
                with gzip.open(state, "rb") as f, open(f"{tmp}/s", "wb") as o:
                    shutil.copyfileobj(f, o)
                Y = lc.read(f"{tmp}/s")[4]
            rows.append([float(q["omega"]), float(q["alpha2"]), int(q["J"]), int(q["M"]),
                         np.log(np.hypot(float(q["re_g"]), float(q["im_g"]))), abs(Y[0, 1] / Y[0, 0]),
                         np.angle(Y[0, 1] / Y[0, 0] ** 3)])
    ref = sorted({(r[1], r[5]) for r in rows if r[0] == FAMILY_REF and r[1] >= FAMILY_FROM})
    ref = [np.array(v) for v in zip(*ref)]
    out = [[r[0], r[1], r[2], r[3], f"{r[4]:.3f}", f"{r[5]:.5f}", f"{r[6]:.4f}", int(in_family(r[1], r[5], r[6], ref))]
           for r in sorted(rows)]
    with open(f"{HERE}/data/tailfac_family.csv", "w", newline="") as f:
        head = "omega alpha2 J M ln_abs_g ratio phase in_family".split()
        csv.writer(f, lineterminator="\n").writerows([head] + out)
    print(len(out), "states,", sum(not r[-1] for r in out), "off the family")


def off_family():
    """(omega, alpha2, J, M, ln|g|) of the states data/tailfac_family.csv marks"""
    path = f"{HERE}/data/tailfac_family.csv"
    return [(float(r["omega"]), float(r["alpha2"]), int(r["J"]), int(r["M"]), float(r["ln_abs_g"]))
            for r in (csv.DictReader(open(path)) if os.path.exists(path) else []) if not int(r["in_family"])]


def allowed(r):
    """whether a row of the table may stand for its shape: long enough, the near part small, harmonics enough"""
    return (float(r["periods"]) >= FEWEST and float(r["near_share"]) <= MOST_NEAR
            and (float(r["alpha2"]) <= HIGH[0] or int(r["M"]) >= HIGH[1]))


AGREE = 0.1  # how near in ln two runs must be for a value above alpha^2 HIGH[0]


def agree_check(mutate):
    """True unless two runs 1.1 apart at a high shape give no value, nor two of one J, and two 0.02 apart of two J
    give one"""
    def row(J, far, M=21):
        return dict(omega=10, alpha2=0.9, J=J, M=M, periods=1.5, near_share=0, near_turn_effect=0, spread=0.001,
                    re_ln_far=far, im_ln_far=-1.4)

    apart = judge([row(340, -3.0), row(360, -1.9)], 10 if mutate == "agree" else AGREE)
    near = judge([row(340, -3.86), row(360, -3.84)])
    one = judge([row(340, -3.86), row(340, -3.84, 29)], other_J=mutate != "onej")
    refused, taken = not any(r["best"] for r in apart), any(r["best"] for r in near)
    alone = not any(r["best"] for r in one)
    ok = refused and taken and alone
    print(f"agree: runs apart refused {refused}, one J refused {alone}, runs near taken {taken}: "
          f"{'PASS' if ok else 'FAIL'}")
    return not ok


def judge(rows, agree=AGREE, other_J=True):
    """marks the row that stands for each omega and shape (`best`, of the most harmonics and then powers among the
    allowed; above HIGH[0] only if an allowed run of another J is within `agree` of it: runs of one J share the
    window, and so its error) and gives each row an error in ln of the far part: the largest of its spread, what the other angle of K
    moves it, a tenth of the near part's share (the size of K), and, for the best row, its distance from the other
    allowed runs at other J, M or scale.  None of these is a bound"""
    G = {}
    for r in rows:
        G.setdefault((float(r["omega"]), float(r["alpha2"])), []).append(r)
    far = lambda r: complex(float(r["re_ln_far"]), float(r["im_ln_far"]))
    turn = lambda d: complex(d.real, (d.imag + np.pi) % (2 * np.pi) - np.pi)
    for group in G.values():
        good = [r for r in group if allowed(r)]
        top = max(good, key=lambda r: (int(r["M"]), int(r["J"]))) if good else None
        if top and float(top["alpha2"]) > HIGH[0]:
            if not any(abs(turn(far(q) - far(top))) <= agree for q in good
                       if q is not top and (int(q["J"]) != int(top["J"]) or not other_J)):
                top = None
        for r in group:
            err = max(float(r["spread"]), float(r["near_turn_effect"]), 0.1 * float(r["near_share"]))
            if r is top:
                err = max([err] + [abs(turn(far(q) - far(r))) for q in good if q is not r])
            r["best"], r["err_ln_far"], r["runs"] = int(r is top), f"{err:.5f}", len(good)
    return rows


def solve_rows(A, y):
    """the complex c nearest A c = y for a real matrix A, by la.lstsq"""
    sys.path.append(os.path.join(HERE, "..", "proof"))
    if "md" in OPT:
        sys.path.append(OPT["md"])  # where multidouble is installed, if not in this Python
    import la

    return np.array([complex(a, b) for a, b in zip(la.lstsq(A, y.real, cov=False).x, la.lstsq(A, y.imag, cov=False).x)])


def fit_powers(x, y, terms, weight):
    """the complex coefficients of x^0 .. x^(terms-1) nearest y, each row weighted"""
    return solve_rows(np.array([x**p for p in range(terms)]).T * weight[:, None], y * weight)


def expand(x, t, rho):
    """ln tau = alpha^2 rho + alpha^4 rho_2 + alpha^6 rho_3 + ... from readings t at the shapes x = alpha^2.  Returns
    the slope fitted with rho left free, then rho_2, rho_3 with rho held, each with its spread: the largest distance
    over 3 and 4 terms and over the shapes up to 0.15 and all of them"""
    got, free = [], []
    for top in (0.151, 0.26):
        use = x <= top
        for terms in (3, 4):
            if use.sum() < terms + 1:
                continue
            # the reading's error is near even in ln tau, so rho_2 = (ln tau / x - rho) / x carries it over x^2
            got.append(fit_powers(x[use], (t[use] / x[use] - rho) / x[use], terms, x[use] ** 2))
            free.append(fit_powers(x[use], t[use] / x[use], terms + 1, x[use])[0])
    best = got[-1]
    return free[-1], best[:2], np.array([max(abs(g[n] - best[n]) for g in got) for n in (0, 1)])


SERIES_BAR = 0.15  # how far the freely fitted slope may stand from rho, which is found apart from these solves


def series(out, mutate):
    import ladder_law_resonance as res

    failed = False
    for omega, (x, t) in values().items():
        use = x <= (0.26 if omega < 26 else 0.08)  # at 28 the third order takes over past 0.08
        if use.sum() < 4:
            continue
        x, t = x[use] * (1.05 if mutate == "alpha" else 1), t[use]
        rho, scatter = res.rho(omega)
        free, (r2, r3), spread = expand(x, t, rho)
        failed |= abs(free - rho) > SERIES_BAR
        out.append([omega, len(x), f"{x[-1]:.3f}", f"{rho.real:.4f}", f"{rho.imag:.4f}", f"{scatter:.4f}",
                    f"{free.real:.4f}", f"{free.imag:.4f}", f"{abs(free - rho):.4f}", f"{r2.real:.3f}", f"{r2.imag:.3f}",
                    f"{spread[0]:.3f}", f"{abs(r2):.3f}", f"{np.angle(r2):.4f}", f"{r3.real:.2f}", f"{r3.imag:.2f}",
                    f"{spread[1]:.2f}"])
        print(*out[-1])
    return failed


def family_check(mutate):
    """True unless a center a quarter off in its ratio is refused and the reference's own centers pass"""
    ref = [np.array([0.5, 0.65, 0.8, 0.87]), np.array([0.042, 0.062, 0.092, 0.113])]
    tol = 1.0 if mutate == "family" else FAMILY_RATIO
    good = all(in_family(a2, y, -np.pi, ref, tol) for a2, y in zip(*ref))
    refused = not in_family(0.8, 0.092 * 1.25, -np.pi, ref, tol)
    print(f"family: own centers accepted {good}, one a quarter off refused {refused}: "
          f"{'PASS' if good and refused else 'FAIL'}")
    return not (good and refused)


def planted(mutate):
    """the fit of `expand` on a made-up series with the sizes of the real one and its reading error"""
    x = np.array([0.025, 0.05, 0.075, 0.1, 0.15, 0.2, 0.25])
    rho, r2, r3, r4, r5 = -4.5 + 1.45j, -3 - 5j, 8 + 12j, -20 - 15j, 30 + 10j
    rng = np.random.default_rng(1)
    t = rho * x + r2 * x**2 + r3 * x**3 + r4 * x**4 + r5 * x**5 + 2e-2 * x * (rng.normal(size=7) + 1j * rng.normal(size=7)) / 20
    free, (got2, got3), spread = expand(x * (1.05 if mutate == "alpha" else 1), t, rho)
    ok = abs(free - rho) < SERIES_BAR and abs(got2 - r2) < 0.5 and abs(got3 - r3) < 6
    print(f"planted: rho_2 {got2:.3f} for {r2}, spread {spread[0]:.3f}; rho_3 {got3:.2f} for {r3}; "
          f"free rho off by {abs(free - rho):.4f}: {'PASS' if ok else 'FAIL'}")
    return not ok


K_FORMS = {"1.5 ln": lambda w: 1.5 * np.log(w) + 2.10 - 9.98 / w, "2 ln": lambda w: 2 * np.log(w) + 0.19 - 23.3 / w**2}


SHAPES_FROM = 0.5  # the balance reads ln R in alpha^2 from here on
FEWEST = 0.7  # periods of the swing a reading must span: a fifth of one was off by 0.16 in ln tau at alpha^2 0.87
MOST_NEAR = 0.3  # the near part's share of a reading above which the far part rests on the fitted K
HIGH = 0.875, 21  # above this alpha^2 fewer harmonics than this are off: 13 by 0.12 in ln at 0.885, by 0.004 at 0.87


def values():
    """{omega: (alpha^2, ln of the far part)} from data/tailfac.csv: its best rows, the angle continued from alpha^2 = 0"""
    best = {}
    for r in csv.DictReader(open(f"{HERE}/data/tailfac.csv")):
        if int(r["best"]):
            best[float(r["omega"]), float(r["alpha2"])] = None, complex(float(r["re_ln_far"]), float(r["im_ln_far"]))
    out = {}
    for omega in sorted({w for w, _ in best}):
        a2 = np.array(sorted(x for w, x in best if w == omega))
        t = np.array([best[omega, x][1] for x in a2])
        angle = np.unwrap(np.r_[0, t.imag])[1:]
        out[omega] = a2, t.real + 1j * angle
    return out


def interpolant(table_, drop=None):
    """ln tau(omega, alpha^2) from the table.  At each omega ln R = ln tau - ln F0 of the shapes from SHAPES_FROM on is a
    cubic in alpha^2 (a parabola through fewer than five), each row weighted by 1 over its error; over the omega that
    reach the shape within 0.07 above their last point a natural cubic spline in omega.  A spline in alpha^2 is no use:
    carried past the noisy top shapes it gave ln tau = +4 at omega 9.65"""
    from scipy.interpolate import CubicSpline

    errors = {(float(r["omega"]), float(r["alpha2"])): float(r["err_ln_far"])
              for r in csv.DictReader(open(f"{HERE}/data/tailfac.csv")) if int(r["best"])}
    lines = {}
    for w, (a2, t) in table_.items():
        use = a2 >= SHAPES_FROM
        if use.sum() < 3 or (drop is not None and abs(w - drop) < 1e-3):
            continue
        x = a2[use]
        y = t[use] - np.array([ln_F0(q) for q in x])
        weight = 1 / np.array([max(errors[w, q], 0.005) for q in x])
        lines[w] = fit_powers(x, y, 4 if len(x) >= 5 else 3, weight), x[-1]

    def ln_tau(omega, alpha2):
        ws = [w for w, (_, last) in lines.items() if alpha2 < last + 0.07]
        v = [lines[w][0] @ alpha2 ** np.arange(len(lines[w][0])) for w in ws]
        return ln_F0(alpha2) + CubicSpline(ws, v, bc_type="natural")(omega)

    return ln_tau


def ahead(omega, to, least=0.8):
    """ln tau at the shape `to` above the table's shapes: ln R = ln tau - ln F0 of the shapes from `least` on, carried by
    polynomials in alpha^2 of degree 1, 2, 3 through the nearest degree + 1 points and one least-squares line, F0 added
    back.  Returns rows (form, ln |tau|, angle); their spread is all the error this has"""
    x, t = values()[omega]
    t = t[x >= least - 1e-9]
    x = x[x >= least - 1e-9]
    r = t - np.array([ln_F0(a2) for a2 in x])
    rows = []
    for name, degree, n in (("line", 1, 2), ("parabola", 2, 3), ("cubic", 3, 4), ("line_all", 1, len(x))):
        if n <= len(x):
            A = np.array([(x[-n:] - to) ** p for p in range(degree + 1)]).T
            v = solve_rows(A, r[-n:])[0] + ln_F0(to)
            rows.append([omega, to, name, n, f"{x[-n]:.4f}", f"{x[-1]:.4f}", f"{v.real:.4f}", f"{v.imag:.4f}"])
            print(*rows[-1])
    return rows


def tangent(omega, alpha2, flat=0.8):
    """what the tangent reading of the two parts (notes/ARMS_APART.md) leaves out at a solution near (omega, alpha2).
    With g = tail (tau + K e^(l + i m)), l the size condition and m = pi times the phase condition, and g = 0:
    dg/dl = -tail tau (1 - d ln(tau/K)/dl), so the reading with K and tau held is off by that factor, and likewise for m.
    d ln tau / d alpha^2 is the slope at omega of the table's top shapes, d ln tau / d omega that of the shape `flat`
    over the nearest three omega; K depends on omega alone, which is an assumption.  Returns rows"""
    table_ = values()
    x, t = table_[omega]
    da = np.polyder(np.polyfit(x[-3:], t[-3:], 2))
    ws = sorted((w for w, (a2, _) in table_.items() if np.isclose(a2, flat).any()), key=lambda w: abs(w - omega))[:3]
    v = [table_[w][1][np.isclose(table_[w][0], flat)][0] for w in ws]
    dw = np.polyder(np.polyfit(ws, v, len(ws) - 1))
    F = np.array([np.polyval(da, alpha2), np.polyval(dw, omega) - (1.5 / omega + 9.47 / omega**2)])

    def lm(w, a2):
        phase, size = tail.conditions(shape_k(a2), w)
        return np.array([size, np.pi * phase])

    h = 1e-5
    M = np.array([(lm(omega, alpha2 + h) - lm(omega, alpha2 - h)) / 2 / h,
                  (lm(omega + h, alpha2) - lm(omega - h, alpha2)) / 2 / h]).T
    F_l, F_m = np.linalg.solve(M.T, F)
    rows = []
    for name, off in (("size_only", -F_l), ("phase_only", -F_m / 1j), ("mean", -(F_l + F_m / 1j) / 2)):
        rows.append([omega, alpha2, name, len(ws), f"{F[0].real:.3f}", f"{F[0].imag:.3f}", f"{F[1].real:.3f}",
                     f"{F[1].imag:.3f}", f"{off.real:.5f}", f"{off.imag:.5f}"])
        print(*rows[-1])
    return rows


NEARFIT_BAR = 0.05  # the largest misfit of a reading, over the far part's size, that the two parts may leave


def nearfit(omega, least, degree, mutate=""):
    """K from the held readings themselves: reading = far + K e^(l + i m), ln far a polynomial of `degree` in alpha^2, l the
    size condition and m = pi times the phase condition, fitted to the table's readings from the shape `least` on by
    Gauss-Newton on (model - reading) / |far|, which stays fair where the two parts cancel.  Returns (ln |K|, K's angle in turns, ln far at the shapes, the shapes, the
    largest misfit)"""
    best = {}
    for r in csv.DictReader(open(f"{HERE}/data/tailfac.csv")):
        a2 = float(r["alpha2"])
        # the reading itself, whatever the near part's share
        if (float(r["omega"]) == omega and a2 >= least and float(r["periods"]) >= FEWEST
                and (a2 <= HIGH[0] or int(r["M"]) >= HIGH[1]) and (a2 not in best or (int(r["M"]), int(r["J"])) > best[a2][0])):
            best[a2] = (int(r["M"]), int(r["J"])), complex(float(r["re_ln_tau"]), float(r["im_ln_tau"]))
    x = np.array(sorted(best))
    if len(x) < degree + 3:
        return None
    t = np.array([best[a2][1] for a2 in x])
    g = []
    for a2 in x:
        phase, size = tail.conditions(shape_k(a2), omega)
        g.append(-1e3 if mutate == "none" else size + 1j * np.pi * phase)
    g = np.array(g)
    u = (x - x.mean()) / np.ptp(x)
    P = np.array([u**p for p in range(degree + 1)]).T

    def miss(c, scale):
        return (np.exp(P @ c[:-1]) + np.exp(c[-1] + g) - np.exp(t)) / scale

    K0 = 1.5 * np.log(omega) + 2.320 - 9.47 / omega + 2j * np.pi * NEAR_TURN
    c = np.r_[t[0], np.zeros(degree), K0].astype(complex)
    for _ in range(100):
        scale = np.abs(np.exp(P @ c[:-1]))  # the far part's size, held while one step is made
        r = miss(c, scale)
        J = np.array([(miss(c + 1e-7 * e, scale) - r) / 1e-7 for e in np.eye(len(c))]).T  # analytic in c
        J = J[:, : len(c) - 1] if mutate == "none" else J  # no near part: K is not an unknown
        A = np.block([[J.real, -J.imag], [J.imag, J.real]])
        step = solve_rows(A, -np.r_[r.real, r.imag].astype(complex)).real
        step = step[: J.shape[1]] + 1j * step[J.shape[1] :]
        step = np.r_[step, 0] if mutate == "none" else step
        size = 1.0
        while size > 1e-3 and np.linalg.norm(miss(c + size * step, scale)) >= np.linalg.norm(r):
            size /= 2
        if size <= 1e-3:
            break
        c = c + size * step
    turns = ((c[-1].imag / 2 / np.pi + 0.5) % 1) - 0.5
    far = lambda a2: complex(np.polyval(c[:-1][::-1], (a2 - x.mean()) / np.ptp(x)))
    return c[-1].real, float(turns), far, x, float(np.abs(miss(c, np.abs(np.exp(P @ c[:-1])))).max())


def balance(ns, tau, drop, mutate):
    from scipy.optimize import fsolve

    stored = {int(r["solution"]): r for r in csv.DictReader(open(f"{HERE}/data/ladder_law_states.csv"))}
    ln_tau = (lambda w, a2: 0j) if tau == "one" else interpolant(values(), drop)
    label = -0.25 if mutate == "label" else -1.25
    out = []
    for name, ln_K in K_FORMS.items():
        for n in ns:
            def miss(v):
                w, k = v[0], float(np.exp(v[1]))
                half, size = tail.conditions(k, w)[0] / 2, tail.conditions(k, w)[1]
                t = ln_tau(w, (1 - k) / (1 + k))
                return [t.real - ln_K(w) - size, half - n - label - t.imag / 2 / np.pi]

            # the start: omega^2 = 1.9 n and the limit's shape, not the stored solution
            v, info, ok, why = fsolve(miss, [np.sqrt(1.9 * n + 20), np.log(0.05)], full_output=True, xtol=1e-10)
            w, k = float(v[0]), float(np.exp(v[1]))
            solved = ok == 1 and max(abs(x) for x in miss(v)) < 1e-6
            d, true = 2 * np.pi / w, 2 * np.pi / float(stored[n]["omega"])
            out.append([name, n, int(solved), f"{w:.6f}", f"{(1 - k) / (1 + k):.5f}", f"{d:.6f}", f"{true:.6f}",
                        f"{100 * (d / true - 1):+.4f}"])
            print(*out[-1])
    return out


def solve(tmp, M, J, a, w, Y, Z, threads):
    lc.write(f"{tmp}/in", M, J, a, w, Y, Z)
    t = subprocess.run(
        ["nice", "-n", "10", lc.EXE, f"{tmp}/in", f"{tmp}/out", "0", "1", threads, "30", OPT.get("tol", "1e-10")],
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


def hold(tmp, M, J, a, w, alpha2, Y, Z, threads, start):
    """Newton at the shape alpha2 from (Y, Z): the first harmonic's size is moved until the field's power is the shape's.
    Returns (Y, Z, g); the run ends if the size cannot be moved"""
    L = law.power(shape_k(alpha2)) * w * w
    step, g = 1.0 * w / 6, None
    while True:
        d = np.sqrt(L * (np.abs(Y[0, 0]) ** 2 / half_square(Y))) - abs(Y[0, 0])
        if abs(d) < 1e-6 * abs(Y[0, 0]) and g is not None:
            return Y, Z, g
        q = (abs(Y[0, 0]) + float(np.clip(d, -step, step))) / abs(Y[0, 0])
        if (o := solve(tmp, M, J, a, w, Y * q, Z * q, threads)) is None:
            step /= 2
            if step < 1e-2:
                sys.exit(f"stopped at A {abs(Y[0, 0]):.4f} on the way to alpha2 {alpha2}")
            continue
        Y, Z, g = o
        print(f"  A {abs(Y[0, 0]):.6f} ln|g| {np.log(abs(g)):.2f}  {time.time() - start:.0f} s", flush=True)


def carry(path, tmp, w, J, M, a, alpha2, threads):
    """the fields at (w, J, M, a) from a kept state at another omega, J, M or map scale: omega, J and a omega^2 are
    moved in steps of --dw in omega, the series re-expanded and the fields scaled with omega at each"""
    import math

    with gzip.open(path, "rb") as f, open(f"{tmp}/from", "wb") as o:
        shutil.copyfileobj(f, o)
    _, J0, a0, w0, Y, Z = lc.read(f"{tmp}/from")
    n = max(1, math.ceil(abs(w - w0) / float(OPT.get("dw", 1.0)) - 1e-9))
    b, v, start = a0, w0, time.time()
    for i in range(1, n + 1):
        wi, Ji = w0 + (w - w0) * i / n, round(J0 + (J - J0) * i / n)
        ai = (a0 * w0 * w0 + (a * w * w - a0 * w0 * w0) * i / n) / wi / wi
        Y, Z = (lc.fit(lc.revar(F, b, ai, Ji) if ai != b else F, M, Ji) * (wi / v) for F in (Y, Z))
        Y, Z, _ = hold(tmp, M, Ji, ai, wi, alpha2, Y, Z, threads, start)
        b, v = ai, wi
        print(f"carried to omega {wi:.4f} J {Ji}  ({time.time() - start:.0f} s)", flush=True)
    return Y, Z


def chain(out, w, J, M, alpha2s, size, threads):
    os.makedirs(out, exist_ok=True)
    tmp = f"{out}/tmp_w{w}_J{J}_M{M}"
    os.makedirs(tmp, exist_ok=True)
    K = (M + 1) // 2
    k1 = law.brentq(lambda k: law.power(k) - 0.05**2 / 2 / w**2, 1e-4, 0.99999999)
    a = float(OPT.get("a", 0))
    if not a:
        a = float(np.exp(law.brentq(lambda x: tail.late(k1, w, np.exp(x), J).real - size, -11, 0, xtol=1e-3)))
    if "from" in OPT:
        Y, Z = carry(OPT["from"], tmp, w, J, M, a, alpha2s[0], threads)
    else:
        Y, Z = np.zeros((J + 1, K), complex), np.zeros((J + 1, K), complex)
        Y[0, 0] = 0.05
        if (o := solve(tmp, M, J, a, w, Y, Z, threads)) is None:
            sys.exit("the first solve failed")
        Y, Z = o[:2]
    for alpha2 in alpha2s:
        start = time.time()
        Y, Z, g = hold(tmp, M, J, a, w, alpha2, Y, Z, threads, start)
        with open(f"{tmp}/out", "rb") as f, gzip.open(state_name(out, w, alpha2, J, M), "wb", compresslevel=6) as gz:
            shutil.copyfileobj(f, gz)
        append(f"{out}/states.csv" if "states" not in OPT else OPT["states"], "omega alpha2 J M a re_g im_g".split(),
               [[w, alpha2, J, M, repr(a), repr(g.real), repr(g.imag)]])
        rows = record(out, w, alpha2, J, M, a, Y, g)
        read = "no reading" if not rows else (f"power {rows[0][0]} S {rows[0][1]:.4f} ln tau {rows[0][4].real:.4f} "
                                              f"{rows[0][4].imag:.4f}i")
        print(f"alpha2 {alpha2}: {read}  ({time.time() - start:.0f} s)", flush=True)


SPEED = 0.5525  # turn of rho_2 in radians per unit of omega, ln(a^3 / b^2) of five waves in resonance
FIT_TO = 20.0
FORM_BAR = 0.3


def form(mutate=""):
    """rho_2(omega) of data/tailfac_series.csv as C omega^p e^(i s omega), with s free (four numbers) and with s = SPEED
    (three), against the complex quadratic c0 + c1 omega + c2 omega^2 in its two lowest orders (four).  Fits use
    omega <= FIT_TO; every larger omega is predicted blind.  True if the power law misses a blind value by FORM_BAR of
    its size"""
    R = list(csv.DictReader(open(f"{HERE}/data/tailfac_series.csv")))
    w = np.array([float(r["omega"]) for r in R])
    y = np.array([complex(float(r["re_rho2"]), float(r["im_rho2"])) for r in R])
    err = np.array([float(r["spread2"]) for r in R]) / np.abs(y)
    if mutate == "conj":
        y = np.where(w > FIT_TO, y.conj(), y)
    angle = [np.angle(y[0])]
    for i in range(1, len(w)):
        ahead = angle[-1] + SPEED * (w[i] - w[i - 1])
        angle.append(ahead + np.angle(y[i] / np.exp(1j * ahead)))
    t = np.log(np.abs(y)) + 1j * np.array(angle)
    use, one, zero = w <= FIT_TO, np.ones_like(w), np.zeros_like(w)
    out = []

    def power_law(free):
        # real unknowns ln C, arg C, p and s
        A = np.vstack([np.array([one, zero, np.log(w)] + [zero] * free).T, np.array([zero, one, zero] + [w] * free).T])
        b = np.concatenate([t.real, t.imag - (0 if free else SPEED * w)])
        x = solve_rows(A[np.tile(use, 2)], b[np.tile(use, 2)]).real
        m = A @ x + np.concatenate([zero, zero if free else SPEED * w])
        return np.exp(m[: len(w)] + 1j * m[len(w) :]), [np.exp(x[0]), x[1], x[2], x[3] if free else SPEED]

    def quadratic():
        A = np.array([one, w]).T
        x = solve_rows(A[use], y.real[use]) + 1j * solve_rows(A[use], y.imag[use])
        return A @ x, [x[0].real, x[0].imag, x[1].real, x[1].imag]

    worst = {}
    for name, (model, x) in (("power_speed_free", power_law(1)), ("power_speed_theory", power_law(0)),
                             ("linear", quadratic())):
        miss = np.abs(model - y) / np.abs(y)
        worst[name] = miss[~use].max()
        for i in range(len(w)):
            out.append([name, w[i], "fit" if use[i] else "blind", f"{miss[i]:.4f}", f"{err[i]:.4f}",
                        f"{model[i].real:.3f}", f"{model[i].imag:.3f}"] + [f"{q:.5f}" for q in x])
        print(f"{name:18s} numbers {' '.join(f'{q:.4f}' for q in x)}  largest miss fit {miss[use].max():.3f} "
              f"blind {miss[~use].max():.3f}")
    if not mutate:
        head = "form omega used miss spread2_over_size re_model im_model x0 x1 x2 x3".split()
        with open(f"{HERE}/data/tailfac_form.csv", "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([head] + [r + [""] * (len(head) - len(r)) for r in out])
    return not worst["power_speed_theory"] <= FORM_BAR


if __name__ == "__main__":
    v = [x for x in ARGS if not x.startswith("--")]
    if v[:1] == ["chain"]:
        lc.EXE = os.path.abspath(OPT["exe"])
        chain(v[1], float(v[2]), int(v[3]), int(v[4]), [float(x) for x in v[5].split(",")],
              float(OPT.get("size", 75)), OPT.get("threads", "1"))
    elif v[:1] == ["read"]:
        again(v[1])
    elif v[:1] == ["table"]:
        table(v[1:])
    elif v[:1] == ["check"]:
        bad = planted(OPT.get("mutate", "")), near_check(OPT.get("mutate", "")), family_check(OPT.get("mutate", "")), agree_check(OPT.get("mutate", ""))
        sys.exit(int(any(bad)))
    elif v[:1] == ["family"]:
        family(v[1:])
    elif v[:1] == ["form"]:
        bad = form(OPT.get("mutate", ""))
        print("FAIL" if bad else "PASS")
        sys.exit(int(bad))
    elif v[:1] == ["series"]:
        rows = []
        failed = series(rows, OPT.get("mutate", ""))
        if not OPT.get("mutate"):
            head = ("omega points alpha2_to re_rho im_rho rho_scatter re_free_rho im_free_rho free_miss re_rho2 im_rho2 "
                    "spread2 abs_rho2 arg_rho2 re_rho3 im_rho3 spread3")
            with open(f"{HERE}/data/tailfac_series.csv", "w", newline="") as f:
                csv.writer(f, lineterminator="\n").writerows([head.split()] + rows)
        sys.exit(int(failed))
    elif v[:1] == ["ahead"]:
        rows = ahead(float(v[1]), float(v[2]))
        with open(f"{HERE}/data/tailfac_ahead.csv", "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(["omega alpha2_to form points from last re_ln_tau im_ln_tau".split()] + rows)
    elif v[:1] == ["tangent"]:
        rows = tangent(float(v[1]), float(v[2]))
        with open(f"{HERE}/data/tailfac_tangent.csv", "w", newline="") as f:
            head = "omega alpha2 form omegas re_dF_da2 im_dF_da2 re_dF_domega im_dF_domega re_off_ln im_off_angle".split()
            csv.writer(f, lineterminator="\n").writerows([head] + rows)
    elif v[:1] == ["nearfit"]:
        omega, at = float(v[1]), float(v[2])
        rows = []
        for least in [float(q) for q in OPT.get("from-shape", "0.8,0.86,0.88").split(",")]:
            for degree in (1, 2, 3):
                if (got := nearfit(omega, least, degree, OPT.get("mutate", ""))) is None:
                    continue
                lnK, turns, far, x, worst = got
                rows.append([omega, least, degree, len(x), f"{lnK:.3f}", f"{turns:.4f}", at, f"{far(at).real:.4f}",
                             f"{far(at).imag:.4f}", f"{worst:.4f}"])
                print(*rows[-1])
        bad = max(float(r[-1]) for r in rows) > NEARFIT_BAR
        if not OPT.get("mutate") and not bad:
            path = f"{HERE}/data/tailfac_nearfit.csv"
            head = "omega alpha2_from degree shapes ln_K K_turns alpha2_at re_ln_far im_ln_far largest_misfit".split()
            kept = [r for r in list(csv.reader(open(path)))[1:] if (r[0], r[6]) != (str(omega), str(at))] if os.path.exists(path) else []
            with open(path, "w", newline="") as f:
                csv.writer(f, lineterminator="\n").writerows([head] + sorted(kept + [list(map(str, r)) for r in rows],
                                                                              key=lambda r: (float(r[0]), float(r[6]))))
        sys.exit(int(bad))
    elif v[:1] == ["balance"]:
        ns = [int(x) for x in OPT.get("n", "10,15,24,33,45,60").split(",")]
        if not {"n", "tau", "drop", "mutate"} & set(OPT):
            # the table's values, the limit without the factor, and the table without its top omega at high shapes
            out = []
            for tau, drop in (("table", None), ("one", None), ("table", 9.996)):
                out += [[tau, "" if drop is None else drop] + r for r in balance(ns, tau, drop, "")]
            with open(f"{HERE}/data/tailfac_balance.csv", "w", newline="") as f:
                head = "tau omega_left_out K solution solved omega alpha2 Delta Delta_stored percent".split()
                csv.writer(f, lineterminator="\n").writerows([head] + out)
        else:
            balance(ns, OPT.get("tau", "table"), float(OPT["drop"]) if "drop" in OPT else None, OPT.get("mutate", ""))
    else:
        sys.exit(__doc__)
