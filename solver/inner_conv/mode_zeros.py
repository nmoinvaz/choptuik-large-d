#!/usr/bin/env python3
"""mode_zeros.py: sign changes of the test field's modes on the echoing solutions at D = infinity (#1330, notes/MODE_ZEROS.md).

A test field u on the solution obeys u_s = D^2 u (proof/A_all_modes_shift.md); its modes e^(lam tau) chi(tau, u) are the eigenvectors of mode_tensor.py's operator with l = 0, and Q = (d_tau + 2T) chi / c is
(up to a positive factor) Du. Every eigenvalue is read in the odd class, folded to 0 <= Im <= omega (the constant 1 is at Im = omega). A rate is used only when it moves by less than 1e-3 between (J, M),
(J - 8, M) and (J, M - 4). Zeros are counted for Re(e^(i th) e^(lam tau) chi) along tau, per period 2 pi / omega of the solution (an echo), on rays of fixed u (u = r^2/(n t^2); 0, 25, 50, 75 % of the series'
radius) and on lines of fixed s (the last two echoes before u reaches 25, 50, 75 %). The background's coefficients are taken at the radius q rho (the eigenvalues do not depend on q, float64's errors do).

States, in DIR (from solver/inner_conv):
    conv.py zero first 46 0.05 3,7,13,17 --out=first_inf.npz
    conv.py zero second 46 0.0361 5,7,9,11,13,15,17,19,21 --out=second_inf.npz
    third_inf.npz: conv.py zero does not reach the third solution (it stops at the M = 3 zero, and M 5 lands on another one). Take s3_Dinf_M21_J140.npz of I361-ladder-dh610/states3 in the raw-data repository,
        mode_zeros.py convert s3_Dinf_M21_J140.npz third_u.npz 60 0.0222222222
        conv.py go third_u.npz 21:60:0.0222222222:inf,31:60:0.0222222222:inf --out=third_polish      (the file third_polish_31_60_inf.npz is third_inf.npz)
    fourth_inf.npz, fifth_inf.npz, sixth_inf.npz, seventh_inf.npz: `convert` only, J 80 or 90, rho 1/60, 1/70, 0.01, 0.01 (states4/s4_Dinf_M21_J120.npz, states5c/s5_Dinf_M25_J120.npz,
        I1326-series-win2/states/walk6c/Dinf.npz, walk7/Dinf.npz); not polished.

    mode_zeros.py convert V.npz OUT.npz J rho         a state of conv_v.py (series in v = u/(u + a)) as a state of conv.py (series in u, scaled by rho^j); exit 1 when |R| in u is above 1e-4
    mode_zeros.py table --states=DIR --csv=data/mode_zeros.csv [--only=first,second --q=]    data/mode_zeros.csv: solutions first, second, third; runs its checks (exit 1 on a failure)
    mode_zeros.py ladder --csv=data/mode_zeros_ladder.csv --table=data/mode_zeros.csv         data/mode_zeros_ladder.csv: the pairs of solutions 2 to 5 from data/modes_by_solution.csv, the zeros per echo
                                                       2 + 2 Im/omega, the gap omega - Im of the top pair and the forecast for solutions 6 and 7; checks the formula against the table
    mode_zeros.py high --states=DIR --name=fifth --k=5 --J=80 --M=25 --q=1.4 --tol=3e-2 --csv=FILE    the same spectrum rows for a state of solutions 4 to 7 (looser tolerance; not a table of the note)
    mode_zeros.py control                             the zero counter on planted signals
    mutations (each makes its command exit 1): period (half the period: control, table), shift (the spherical rates plus 1.9: table), size (the two smaller sizes at J - 30, M - 12: table), y3 (the independent
    count from harmonic 3 only: table), drop (a pair left out: table), scale (A times 1.1: convert), formula (2 + Im/omega: ladder)
Float64 only; no 80-bit longdouble."""
import csv
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ARGV = sys.argv[1:]
kw = dict(v[2:].split("=", 1) for v in ARGV if v.startswith("--"))
pos = [v for v in ARGV if not v.startswith("--")]
mutate = kw.get("mutate"); assert mutate in (None, "period", "shift", "size", "y3", "drop", "scale", "formula")
sys.argv = sys.argv[:1]
import conv  # noqa: E402
import mode_tensor as mt  # noqa: E402

T0 = time.time()
say = lambda *v: print(f"[{time.time() - T0:5.0f} s]", *v, flush=True)


def convert(src, out, J, rho):
    import conv_center as cc
    z = np.load(src); M, J0, A, x = int(z["M"]), int(z["J"]), float(z["a"]), z["x"]
    K = (M + 1) // 2; n = 4 * K * (J0 + 1); assert len(x) == n + 1 and float(z["e"]) == 0
    if mutate == "scale": A *= 1.1
    Y = x[:n].reshape(2, J0 + 1, K, 2); Yc = Y[0, ..., 0] + 1j * Y[0, ..., 1]; s = conv.Conv(M, J, rho); P = np.zeros((J + 1, K), complex)
    with cc.mp.workdps(60):
        for i in range(K): P[:, i] = [complex(c) for c in cc.to_u(list(Yc[:, i]), A, cc.mp.mpf(rho), J)]
    conv.save(out, s, s.pack(P, x[n])); r = np.linalg.norm(s.res(s.pack(P, x[n]))); ok = r < 1e-4
    print(f"{'ok  ' if ok else 'FAIL'}{src}: M {M}, J {J0} in v -> J {J} in u, rho {rho}, Delta {2 * np.pi / x[n]:.12f}, |R| in u {r:.1e} (limit 1e-4; conv.py go polishes it)"); return int(not ok)


class DBg(mt.Bg):
    """mt.Bg with the coefficients taken at the radius q rho (the eigenvalues do not depend on q; the float64 errors do) and the harmonic products formed by direct convolution in place of the FFT (the FFT's error is a fraction of the largest entry and swamps the small ones; the third solution needs this)"""

    def __init__(s, path, H=48, q=1.0):
        sv, x = conv.load(path); D, w = sv.unpack(x); s.J, s.M, s.rho, s.e, s.w, s.H = sv.J, sv.M, sv.rho, sv.e, float(w), H; J, e, rho = s.J, s.e, s.rho
        e1 = e / (1 - e); s.n = np.inf if not e else 1 / e; m = np.arange(-H, H + 1); cv = lambda a, b: np.convolve(a, b)[H:3 * H + 1]
        Y = np.zeros((J + 1, 2 * H + 1), complex)
        for mm in range(-sv.L, sv.L + 1):
            if abs(mm) <= H: Y[:, mm + H] = D[:J + 1, mm + sv.L]
        Z, c, E, P = (np.zeros_like(Y) for _ in range(4)); c[0, H] = 1; zero = np.zeros(2 * H + 1, complex)

        def sg(f, g, k0, k1): return sum((cv(f[k], g[k1 - k]) for k in range(k0, k1 + 1)), zero)
        for j in range(J + 1):
            if j: c[j] = rho * sg(c, E, 0, j - 1) / (2 * j)
            cZ = Y[j] * (2 * j + 1 + 1j * m * w) / (1 + e * (2 * j + 1)); Z[j] = cZ - sg(c, Z, 1, j) if j else cZ
            P[j] = (sg(Y, Y, 0, j) + e * rho * sg(Z, Z, 0, j - 1)) / 2
            E[j] = (P[j] + e1 * rho * sum((cv(E[k], P[j - 1 - k] - E[j - 1 - k]) for k in range(j)), zero)) / (1 + e1 * (2 * j + 2))
        cE = np.array([sg(c, E, 0, j) for j in range(J + 1)]); sc = (q ** np.arange(J + 1))[:, None]
        s.Yc, s.Zc, s.cc, s.Ec, s.cE, s.rho = Y * sc, Z * sc, c * sc, E * sc, cE * sc, rho * q


def zero_count(vals, tol=1e-9):
    """sign changes of a real sequence, values below tol of the largest ignored"""
    v = vals[np.abs(vals) > tol * np.abs(vals).max()]; return int(np.sum(v[1:] * v[:-1] < 0))


class Modes:
    """eigenvalues and eigenvectors of the test-field operator at one (J, M) of one background"""

    def __init__(s, bg, J, M, parity="odd"):
        s.bg, s.J, s.M = bg, J, M; s.op = mt.Op(bg, 0, J, M, parity); s.ev, s.vec = mt.spectrum(s.op); s.c = mt.centre(s.op, s.vec)

    def pick(s, re_min=-2.5):
        w = s.bg.w; return [i for i in np.argsort(-s.ev.real) if s.ev[i].real > re_min and -1e-4 < s.ev[i].imag < w * (1 + 1e-6)]

    def series(s, i, tau, uu, which="chi"):
        """e^(-lam tau) times the field at (tau, uu): rows of tau; uu a number"""
        op, bg = s.op, s.bg; v = s.vec[:op.N, i] if which == "chi" else s.vec[op.N:, i]; nm = len(op.mu); S = v.reshape(bg.J + 1 if False else s.J + 1, nm)
        E = np.exp(1j * np.outer(tau, op.mu) * bg.w); return (E @ S.T) @ (uu / bg.rho) ** np.arange(s.J + 1)


PERIOD = lambda w: 2 * np.pi / w / (2 if mutate == "period" else 1)


def density(F, tau, P):
    """sign changes of Re F per period P over the window of tau (the window includes both ends)"""
    return zero_count(F.real) * P / (tau[-1] - tau[0])


def echo_counts(m, i, uus, periods=24, per=200, which="chi", thetas=(0.0, 0.7853981634, 1.5707963268, 2.3561944902)):
    """zeros per echo of Re(e^(i th) e^(i b tau) F) for each u in uus, over `periods` periods; for a real eigenvalue the phase th is the one that makes the field real. (min, max) over th"""
    w = m.bg.w; b = m.ev[i].imag; P = PERIOD(w); tau = np.arange(periods * per + 1) / per * P; out = []
    for uu in uus:
        F = m.series(i, tau, uu, which) * np.exp(1j * b * tau)
        if abs(b) < 1e-3 or abs(b - w) < 1e-3:
            th = -0.5 * np.angle(np.sum(F * F)); ths = (th,)
        else: ths = thetas
        zs = [density(np.exp(1j * t) * F, tau, P) for t in ths]; out.append((min(zs), max(zs)))
    return out


def fixed_s_counts(m, i, uhi, echoes=2, per=400, thetas=(0.0, 0.7853981634, 1.5707963268, 2.3561944902)):
    """zeros of Re u on the line of fixed s whose u reaches uhi at tau = 0 (u = 2 s e^(2 tau)): in each of the last `echoes` periods before tau = 0, latest first. (min, max) over th"""
    w = m.bg.w; b = m.ev[i].imag; P = PERIOD(w); tau = (np.arange(echoes * per + 1) / per - echoes) * P; op = m.op
    S = m.vec[:op.N, i].reshape(m.J + 1, len(op.mu)); A = np.exp(1j * np.outer(tau, op.mu) * w) @ S.T; F = (A * ((uhi * np.exp(2 * tau) / m.bg.rho)[:, None] ** np.arange(m.J + 1))).sum(1) * np.exp(1j * b * tau)
    ths = (-0.5 * np.angle(np.sum(F * F)),) if abs(b) < 1e-3 or abs(b - w) < 1e-3 else thetas; out = []
    for e in range(echoes):
        lo, hi = (echoes - 1 - e) * per, (echoes - e) * per + 1; zs = [zero_count((np.exp(1j * t) * F[lo:hi]).real) for t in ths]; out.append((min(zs), max(zs)))
    return out


SOLUTIONS = (("first", 1, 46, 17, 1.0), ("second", 2, 46, 21, 1.3), ("third", 3, 60, 31, 1.35))   # name, k, J, M, q
FRACTIONS = (0.0, 0.25, 0.5, 0.75)
fmt = lambda z: "/".join(f"{lo:.2f}" if hi - lo < 0.06 else f"{lo:.2f}-{hi:.2f}" for lo, hi in z)


def role(lam, w):
    """what the eigenvalue is: phi (the background field, spherical rate 2), t_shift (rate -1, spherical 1), minus_two (spherical 0), constant (u = 1, no spherical mode), copy (a -1 or -2 at Im = omega), pair, or other"""
    z, atw = abs(lam.imag) < 1e-2, abs(lam.imag - w) < 1e-2
    if z and abs(lam.real) < 2e-2: return "phi"
    if atw and abs(lam.real) < 2e-2: return "constant"
    if z and abs(lam.real + 1) < 2e-2: return "t_shift"
    if z and abs(lam.real + 2) < 2e-2: return "minus_two"
    if atw and abs(lam.real + 1) < 2e-2 or atw and abs(lam.real + 2) < 2e-2: return "copy"
    return "pair" if lam.real > -1.5 and 1e-2 < lam.imag < w - 1e-2 else "other"


def spectrum_rows(name, k, J, M, q, states, tol=1e-3):
    """the eigenvalues with Re > -2.5 and 0 <= Im <= omega that move by less than tol between (J, M), (J - 8, M) and (J, M - 4), with their zero counts"""
    path = os.path.join(states, name + "_inf.npz"); sv, x = conv.load(path); R = sv.report(x)["radius"]; bg = DBg(path, q=q); dJ, dM = (30, 12) if mutate == "size" else (8, 4)
    ms = [Modes(bg, J, M), Modes(bg, J - dJ, M), Modes(bg, J, M - dM)]; rows = []
    for i in ms[0].pick():
        js = [min(m.pick(-3.0), key=lambda j: abs(m.ev[j] - ms[0].ev[i])) for m in ms[1:]]; d = [abs(m.ev[j] - ms[0].ev[i]) for m, j in zip(ms[1:], js)]
        if max(d) > tol: continue
        c0 = np.abs(ms[0].vec[:ms[0].op.N, i].reshape(J + 1, -1)[0]) ** 2; car = int(ms[0].op.mu[np.argmax(c0)])
        us = [f * R for f in FRACTIONS]; zs = [echo_counts(m, j, us) for m, j in zip(ms, [i] + js)]; zq = echo_counts(ms[0], i, us, which="Q")
        fs = [fixed_s_counts(ms[0], i, f * R) for f in FRACTIONS[1:]]
        rows.append(dict(k=k, s_last=fmt([z[0] for z in fs]), s_prev=fmt([z[1] for z in fs]), solution=name, role=role(ms[0].ev[i], bg.w), lam_re=ms[0].ev[i].real, lam_im=ms[0].ev[i].imag, omega=bg.w, change_J=d[0], change_M=d[1], radius_u=R, carrier=car, share=c0.max() / c0.sum(),
                         chi=fmt(zs[0]), chi_Jm8=fmt(zs[1]), chi_Mm4=fmt(zs[2]), Q=fmt(zq)))
        r = rows[-1]; say(f"{name} {r['role']:9s} lam {r['lam_re']:+.6f} {r['lam_im']:+.6f}i  dJ {d[0]:.0e} dM {d[1]:.0e}  zeros chi {r['chi']}  J-8 {r['chi_Jm8']}  M-4 {r['chi_Mm4']}  Q {r['Q']}  fixed s {r['s_last']} | {r['s_prev']}")
    return rows


HEAD = ["k", "solution", "role", "lam_re", "lam_im", "omega", "change_J", "change_M", "radius_u", "carrier", "share", "chi", "chi_Jm8", "chi_Mm4", "Q", "s_last", "s_prev"]


def write(rows, path):
    with open(path, "w", newline="") as h:
        wr = csv.writer(h, lineterminator="\n"); wr.writerow(HEAD)
        for r in rows: wr.writerow([f"{r[c]:.6f}" if c in ("lam_re", "lam_im", "omega") else f"{r[c]:.1e}" if c.startswith("change") else f"{r[c]:.4f}" if c in ("radius_u", "share") else r[c] for c in HEAD])


def spherical_pairs(sol):
    """the spherical modes of data/modes_by_solution.csv above the line, at the largest dd (J, M): (re, im >= 0), pairs once"""
    rows = list(csv.DictReader(open(os.path.join(HERE, "data", "modes_by_solution.csv")))); mine = [r for r in rows if r["solution"] == str(sol) and r["role"] == "above"]
    top = max((r["precision"] == "dd", int(r["J"]), int(r["M"])) for r in mine); mine = [r for r in mine if (r["precision"] == "dd", int(r["J"]), int(r["M"])) == top]
    return [(float(r["re"]), float(r["im"])) for r in mine if float(r["im"]) > 1e-3]


def verify(rows):
    """the checks on the table; returns the number of failures"""
    bad = 0

    def ok(label, cond, info=""):
        nonlocal bad
        bad += not cond; print(f"  [{'ok' if cond else 'FAIL'}] {label} {info}", flush=True)
    if mutate == "drop": rows = [r for r in rows if r["role"] != "pair" or r["k"] != 2]
    sols = sorted({r["k"] for r in rows})
    for k in sols:
        mine = [r for r in rows if r["k"] == k]; by = lambda ro: [r for r in mine if r["role"] == ro]
        ok(f"solution {k}: phi (lam = 0) found, 2 zeros per echo at the center", len(by("phi")) == 1 and abs(float(by("phi")[0]["chi"].split("/")[0].split("-")[0]) - 2) < 0.06, f"({[r['chi'] for r in by('phi')]})")
        ok(f"solution {k}: the constant (Im = omega) found with 0 zeros", len(by("constant")) == 1 and by("constant")[0]["chi"] == "/".join(["0.00"] * 4))
        if k < 3: ok(f"solution {k}: the rate -1 found" + (" and the rate -2" if k == 1 else ""), len(by("t_shift")) == 1 and (k > 1 or len(by("minus_two")) == 1))
        sph = [(re - (1.9 if mutate == "shift" else 2), im) for re, im in spherical_pairs(k)]; got = [(r["lam_re"], r["lam_im"]) for r in by("pair")]
        near = lambda a, b: abs(complex(*a) - complex(*b))
        ok(f"solution {k}: the {len(sph)} pair(s) of the spherical modes, minus 2, are test-field eigenvalues", len(got) == len(sph) and all(min(near(g, s) for g in got) < 2e-3 for s in sph),
           f"(largest distance {max([min([near(g, s) for g in got] or [float('inf')]) for s in sph] or [0]):.1e}; table has {len(got)})")
        ok(f"solution {k}: every mode's zero counts agree at (J, M), (J - 8, M) and (J, M - 4)", all(r["chi"] == r["chi_Jm8"] == r["chi_Mm4"] for r in mine))
        grow = len(by("phi")) + 2 * len(by("pair")); ok(f"solution {k}: growing modes {grow} = 2k - 1", grow == 2 * k - 1)
    return bad


def yzeros(states, name):
    """sign changes per echo of Re Y(tau, 0) (the harmonics of the state's own Y at the center), read without mode_tensor's operator"""
    sv, x = conv.load(os.path.join(states, name + "_inf.npz")); D, w = sv.unpack(x); P = PERIOD(float(w)); tau = np.arange(24 * 200 + 1) / 200 * P; mus = np.arange(-sv.L, sv.L + 1)
    keep = (np.abs(mus) == 3) if mutate == "y3" else np.ones(len(mus), bool); F = (np.exp(1j * np.outer(tau, mus) * float(w)) * D[0, :len(mus)][None]) [:, keep].sum(1)
    return density(F, tau, P)


def table():
    rows = []
    for name, k, J, M, q in SOLUTIONS:
        if "only" in kw and name not in kw["only"].split(","): continue
        if os.path.exists(os.path.join(kw["states"], name + "_inf.npz")): rows += spectrum_rows(name, k, J, M, float(kw.get("q", q)), kw["states"])
        else: say(f"{name}: no state, skipped")
    write(rows, kw["csv"]); bad = verify(rows)
    for r in rows:
        if r["role"] == "phi":
            y = yzeros(kw["states"], r["solution"]); q0 = float(r["Q"].split("/")[0].split("-")[0]); c = abs(y - q0) < 0.06; bad += not c
            print(f"  [{'ok' if c else 'FAIL'}] solution {r['k']}: zeros of Du for phi ({q0:.2f}) = zeros of Re Y at the center ({y:.2f})")
    print("PASS" if not bad else f"{bad} FAILED"); return int(bool(bad))


def high():
    """solutions 4 to 7 (states made by `convert` from the raw-data repository's series in v, and not polished): the same spectrum rows; for 4 and 5 the pairs of data/modes_by_solution.csv minus 2 are compared"""
    name, k, J, M, q = kw["name"], int(kw["k"]), int(kw["J"]), int(kw["M"]), float(kw.get("q", 1.3))
    rows = spectrum_rows(name, k, J, M, q, kw["states"], float(kw.get("tol", 1e-3))); write(rows, kw["csv"]); got = [(r["lam_re"], r["lam_im"], r["omega"]) for r in rows if r["role"] == "pair"]
    for g in sorted(got, key=lambda g: g[1]): print(f"  pair {g[0]:+.6f} {g[1]:+.6f}i  Im/omega {g[1] / g[2]:.4f}  zeros per echo 2 + 2 Im/omega = {2 + 2 * g[1] / g[2]:.3f}")
    if k <= 5:
        sph = [(re - 2, im) for re, im in spherical_pairs(k)]; d = [min(abs(complex(g[0], g[1]) - complex(*s_)) for g in got) if got else np.inf for s_ in sph]
        for s_, dd in zip(sph, d): print(f"  spherical pair {s_[0]:+.6f} {s_[1]:+.6f}i: nearest test-field eigenvalue at distance {dd:.1e}")
    return 0


def control():
    """the zero counter on planted signals: e^(i k w tau) has 2 k zeros per echo; a sum of harmonics 1 and 3 with a small second term has 2"""
    w = 3.8; P = PERIOD(w); tau = np.arange(24 * 200 + 1) / 200 * P; bad = 0
    for label, F, want in [(f"harmonic {k}", np.exp(1j * k * w * tau), 2 * k) for k in (1, 2, 3, 5)] + [("1 + 0.2 (3)", np.exp(1j * w * tau) + 0.2 * np.exp(3j * w * tau), 2), ("constant", np.ones_like(tau) + 0j, 0)]:
        d = density(F, tau, P); ok = abs(d - want) < 0.06; bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] planted {label}: {d:.2f} zeros per echo, planted {want}")
    print("PASS" if not bad else f"{bad} FAILED"); return int(bool(bad))


W0 = conv.W0
RATIO = {1: 1.0000000030, 2: 1.0988427252, 3: 1.186671041354, 4: 1.265883128458, 5: 1.338444250935, 6: 1.405607201, 7: 1.468593659}   # omega / omega_inf at D = inf: data/conv_solutions.csv, conv_ladder.csv, conv_walk_sol6_M17_J130.csv, conv_walk_sol7_M17_J130.csv


def ladder():
    """data/mode_zeros_ladder.csv: the growing pairs of the test field on solutions 1 to 5 (spherical rates of data/modes_by_solution.csv minus 2), the zeros per echo 2 + 2 Im/omega they should have, the gap omega - Im of the
    top pair, and the forecast of the top pair for solutions 6 and 7 from the gap's differences"""
    rows = []; top = {}
    for k in range(2, 6):
        w = RATIO[k] * W0; pr = sorted(spherical_pairs(k), key=lambda p: p[1])
        for j, (re, im) in enumerate(pr, 1): rows.append([k, j, f"{re - 2:.6f}", f"{im:.6f}", f"{w:.6f}", f"{im / w:.4f}", f"{2 + (1 if mutate == 'formula' else 2) * im / w:.3f}", ""])
        top[k] = (pr[-1][0] - 2, pr[-1][1], w); rows[-1][-1] = f"{w - pr[-1][1]:.4f}"
    g = {k: top[k][2] - top[k][1] for k in top}; d = [g[k + 1] - g[k] for k in (2, 3, 4)]; dd = [d[1] - d[0], d[2] - d[1]]
    r = {k: top[k][0] for k in top}; dr = [r[k + 1] - r[k] for k in (2, 3, 4)]
    step, rstep = d[2], dr[2]
    for k in (6, 7):
        w = RATIO[k] * W0; step += dd[1]; rstep += dr[2] - dr[1]; g[k] = g[k - 1] + step; r[k] = r[k - 1] + rstep
        rows.append([k, "top (forecast)", f"{r[k]:.3f}", f"{w - g[k]:.3f}", f"{w:.4f}", f"{(w - g[k]) / w:.3f}", "", f"{g[k]:.3f}"])
    with open(kw["csv"], "w", newline="") as h:
        wr = csv.writer(h, lineterminator="\n"); wr.writerow(["k", "j", "lam_re", "lam_im", "omega", "im_over_omega", "zeros_per_echo", "gap_omega_minus_im_top"]); wr.writerows(rows)
    for r_ in rows: print(*r_)
    bad = 0; mt_rows = list(csv.DictReader(open(kw["table"]))) if "table" in kw else []
    for r_ in mt_rows:
        if r_["role"] != "pair": continue
        z = [float(v.split("-")[0]) for v in r_["chi"].split("/")][0]; zhi = [float(v.split("-")[-1]) for v in r_["chi"].split("/")][0]; want = 2 + (1 if mutate == "formula" else 2) * float(r_["lam_im"]) / float(r_["omega"])
        ok = z - 0.06 <= want <= zhi + 0.06; bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] solution {r_['k']}, pair at Im {float(r_['lam_im']):.4f}: measured zeros per echo {r_['chi'].split('/')[0]}, 2 + 2 Im/omega = {want:.3f}")
    print("PASS" if not bad else f"{bad} FAILED"); return int(bool(bad))


if __name__ == "__main__":
    if pos[0] == "ladder": sys.exit(ladder())
    if pos[0] == "convert": sys.exit(convert(pos[1], pos[2], int(pos[3]), float(pos[4])))
    elif pos[0] == "table": sys.exit(table())
    elif pos[0] == "control": sys.exit(control())
    elif pos[0] == "high": sys.exit(high())
