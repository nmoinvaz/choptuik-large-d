#!/usr/bin/env python3
"""center_shift.py: is the miss of the period law and of the growing-rate chain a phase that one region adds? (#1326; notes/CENTER_SHIFT.md)

All commands run from the repository's root as `python3 solver/newmath/center_shift.py CMD ...`; each exits 1 when a bar is missed, and each --mutate must exit 1.

  plant [--csv=center_shift_plant.csv] [--mutate=core|norm|levels]    item 1: levels, defects and the phase between them for a solvable radial problem
  table [--csv=center_shift_table.csv]                               item 2, on the solutions: the law's timing (half phase - n) and size remainders, solutions 1 to 100
  offrun STATE W OUT.csv --exe=FILE [--J=150 --M=17 --half=0.7 --step=0.1 --threads=2 --center=0 --keep=FILE.npz]
                                                                     item 2, off the solutions: held solves of the ladder at omega = W, a row of g for each A.  Needs the built ladder
                                                                     (solver/inner_conv/ladder_n.py), a state nN.txt of ladder_climb.py and the folder RAW of the raw-data repository
  offplant RAW/off_w*.csv                                            planted truth for offfit: the same fit on made data with a known zero and the real noise
  offfit RAW/off_w*.csv [--csv=center_shift_off.csv] [--mutate=shift]  tau and K at each omega, their zero (size*, half-phase*) against the solved remainders, and the bars
  split [--csv=center_shift_split.csv] [--mutate=tail]               item 3: the misses at the solutions where the two parts were read, split into the center's source and the tail's factor
  profile RAW/profile_w12_tail.npz [--csv=center_shift_profile.csv]   item 3: the tail's factor power by power (S = what that power sees) from one held solve below solution 12
  chain [--csv=center_shift_chain.csv] [--phase_csv=center_shift_chain_phase.csv] [--mutate=conj|mirror] [--xcut=5]    item 4: the delay T of the stored chains against the limit row, solutions 5 to 11
  light [--mutate=wave]                                              item 5: sympy, the test field after eliminating Q, and the wave equation's scaling at large n
  svg center_shift_table.csv center_shift_off.csv center_shift_chain.csv center_shift.svg    item 6: the graph
  check [RAW]                                                        every command plain and with each mutation

Files, all made by the commands above: center_shift_plant.csv (plant), center_shift_table.csv (table), center_shift_off.csv (offfit), center_shift_split.csv (split),
center_shift_profile.csv (profile), center_shift_chain.csv and center_shift_chain_phase.csv (chain, --phase_csv=), center_shift.svg (svg).  Raw rows of offrun are in RAW = I1326-centershift-sprite/ of choptuik-large-d-raw2.
Float64 and python-flint; no np.longdouble.

The planted problem (atomic units, angular parameter lam = 3/8, so that no logarithm enters and every number is exact in binary): -u''/2 + [lam(lam+1)/(2 r^2) + V(r)] u = E u, with
V = -V0 for r < a (a flat core) and -1/r beyond.  Outside the core u = alpha f + beta g, with f = r^(lam+1)(1+...) and g = r^(-lam)(1+...) the two
Frobenius solutions of the Coulomb equation, analytic in E.  The decaying wave W_{nu,lam+1/2}(2r/nu), nu = (-2E)^(-1/2), is c_f f + c_g g, and
c_g/c_f = -G(nu) sin(pi(nu - lam))/sin(pi(nu + lam)) with G smooth.  A level needs beta/alpha = c_g/c_f.  With rho = -(beta/alpha)/G this is
tan(pi nu) = (1 + rho)/(1 - rho) tan(pi lam): the core alone, at ANY E, gives Lambda(E) = arctan(...)/pi, and the defect is mu(E) = -Lambda(E) mod 1;
a level is where nu(E) = n - mu(E).  The levels come from a finite-difference solve of the whole equation, which shares no code with this.
Needs numpy, scipy, mpmath.  Exit 1 when a bar is missed; --mutate makes the check fail (core: the core phase is made with V0 times 1.1;
norm: G with the wrong power; levels: the finite-difference levels with a wrong V0)."""
import csv
import math
import os
import sys

import numpy as np
from mpmath import mp
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate", "")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def say(ok, text):
    print(("ok   " if ok else "FAIL ") + text, flush=True)
    return not ok


# ---------------------------------------------------------------- item 1: the planted problem
LAM, A_CORE, V0 = 0.375, 1.0, 2.0
RM = 3.0


def coulomb_pair(nu, r):
    """f, g and their r-derivatives at r for E = -1/(2 nu^2), by the Frobenius functions in terms of 1F1 (mpmath, 30 digits)"""
    mp.dps = 30
    nu, r = mp.mpf(nu), mp.mpf(r)
    z = 2 * r / nu
    F1 = lambda a, b: (mp.hyp1f1(a, b, z), a / b * mp.hyp1f1(a + 1, b + 1, z))
    out = []
    for p, a, b in ((LAM + 1, LAM + 1 - nu, 2 * LAM + 2), (-LAM, -LAM - nu, -2 * LAM)):
        h, dh = F1(a, b)
        e = mp.e ** (-r / nu)
        v = r**p * e * h
        dv = e * (p * r ** (p - 1) * h - r**p * h / nu + r**p * dh * 2 / nu)
        out.append((v, dv))
    return out


def G_of(nu):
    mp.dps = 30
    nu = mp.mpf(nu)
    pw = 2 * LAM + 1 if MUT != "norm" else 2 * LAM
    return mp.gamma(2 * LAM + 1) / mp.gamma(-2 * LAM - 1) * (nu / 2) ** pw * mp.gamma(nu - LAM) / mp.gamma(1 + LAM + nu)


def core_state(E, v0, rm=RM):
    """(u, u') at rm from the core alone, by integrating u'' = [lam(lam+1)/r^2 + 2V - 2E] u from r0 outward with the series start"""
    V = lambda r: -v0 if r < A_CORE else -1.0 / r
    r0 = 1e-7
    f = lambda r, y: [y[1], (LAM * (LAM + 1) / r**2 + 2 * V(r) - 2 * E) * y[0]]
    y = [r0 ** (LAM + 1), (LAM + 1) * r0**LAM]
    s1 = solve_ivp(f, [r0, A_CORE], y, method="DOP853", rtol=1e-13, atol=1e-30)
    s2 = solve_ivp(f, [A_CORE, rm], s1.y[:, -1], method="DOP853", rtol=1e-13, atol=1e-30)
    return s2.y[0, -1], s2.y[1, -1]


def defect(E, v0=None):
    """mu(E) in [0, 1) and Lambda from the core alone"""
    v0 = (V0 * 1.1 if MUT == "core" else V0) if v0 is None else v0
    nu = 1 / math.sqrt(-2 * E)
    u, du = core_state(E, v0)
    (f, df), (g, dg) = coulomb_pair(nu, RM)
    det = f * dg - g * df
    al, be = (u * dg - g * du) / det, (f * du - u * df) / det
    rho = -(be / al) / G_of(nu)
    lam_ = float(mp.atan((1 + rho) / (1 - rho) * mp.tan(mp.pi * LAM)) / mp.pi)
    return (-lam_) % 1.0, lam_


def whittaker_ratio_check(nu):
    """c_g/c_f from the Gamma functions against -G sin/sin: the identity behind rho"""
    mp.dps = 30
    nu = mp.mpf(nu)
    cf = mp.rgamma(-LAM - nu) * mp.gamma(-2 * LAM - 1) * (nu / 2) ** (-LAM - 1)
    cg = mp.rgamma(LAM + 1 - nu) * mp.gamma(2 * LAM + 1) * (nu / 2) ** LAM
    return float(abs((cg / cf) / (-G_of(nu) * mp.sin(mp.pi * (nu - LAM)) / mp.sin(mp.pi * (nu + LAM))) - 1))


def fd_levels(v0, nmax, h, R=200.0):
    """the lowest bound levels of the whole equation by finite differences on a uniform grid with a node at r = a (the error is first order in h, because u ~ r^(lam+1), then second; levels_extrap removes both)"""
    N = int(round(R / h))
    r = h * np.arange(1, N + 1)
    V = np.where(r < A_CORE - 1e-12, -v0, -1 / r) + LAM * (LAM + 1) / (2 * r**2)
    d = 1 / h**2 + V
    e = -0.5 / h**2 * np.ones(N - 1)
    w = eigh_tridiagonal(d, e, select="i", select_range=(0, nmax - 1), eigvals_only=True)
    return w


def levels_extrap(v0, nmax):
    w1, w2, w3 = (fd_levels(v0, nmax, h) for h in (0.002, 0.001, 0.0005))
    r1, r2 = 2 * w2 - w1, 2 * w3 - w2
    return (4 * r2 - r1) / 3


def plant_cmd():
    bad = 0
    rows = []
    # 1. the identity behind rho and the core integrator against its exact Bessel form
    bad += say(max(whittaker_ratio_check(x) for x in (2.37, 3.81, 5.62)) < 1e-20, "c_g/c_f = -G sin/sin to 1e-20 at nu = 2.37, 3.81, 5.62")
    from scipy.special import jv, jvp

    E = -0.3
    K = math.sqrt(2 * (E + V0))
    ex = A_CORE**0.5 * jv(LAM + 0.5, K * A_CORE)
    u, du = core_state(E, V0, rm=A_CORE + 1e-9)
    dex = 0.5 * A_CORE**-0.5 * jv(LAM + 0.5, K * A_CORE) + A_CORE**0.5 * K * jvp(LAM + 0.5, K * A_CORE)
    bad += say(abs((du / u) / (dex / ex) - 1) < 1e-6, f"core integrator against sqrt(r) J_(lam+1/2)(K r): log-derivative at a within {abs((du / u) / (dex / ex) - 1):.1e} (bar 1e-6)")
    # 2. levels from the whole equation, and their defects
    n_lev = 6
    Eg = levels_extrap(V0 if MUT != "levels" else 1.1 * V0, n_lev)
    bound = [e for e in Eg if e < 0]
    nus = [1 / math.sqrt(-2 * e) for e in bound]
    # the level number: nu = n - mu, n = ceil(nu) is the largest integer below nothing, so take the n with 0 <= mu < 1; the nodeless level is n = 1
    mu_lev = [(-x) % 1.0 for x in nus]
    # 3. the core's own defect at each level energy and between them
    mu_core = [defect(e)[0] for e in bound]
    dev = [abs(((a - b + 0.5) % 1.0) - 0.5) for a, b in zip(mu_core, mu_lev)]
    for i, (e, nu, a, b) in enumerate(zip(bound, nus, mu_lev, mu_core)):
        rows.append(["level", i + 1, f"{e:.9f}", f"{nu:.7f}", f"{a:.7f}", f"{b:.7f}", f"{dev[i]:.1e}"])
    print("level  E            nu          mu from the level   mu from the core alone   difference")
    for r in rows:
        print("  ".join(str(x) for x in r[1:]))
    bar_lev = 1e-5
    bad += say(max(dev) < bar_lev, f"defect from the core alone = defect from the level, levels 1 to {len(bound)}: worst {max(dev):.1e} (bar {bar_lev:g})")
    # 4. between the levels: a Ritz fit through the levels' defects alone predicts the core's mu at the midpoints
    nu_pts = np.array(nus)
    unwrap = np.unwrap(2 * np.pi * np.array(mu_lev)) / (2 * np.pi)
    # Ritz in nu: mu(E) = c0 + c1/ (nu-term) -> a quadratic in E through levels 3..7 (Ritz expansion in the energy)
    sel = list(range(2, len(bound)))
    P = np.polyfit([bound[i] for i in sel], [unwrap[i] for i in sel], 2)
    mids = [(bound[i] + bound[i + 1]) / 2 for i in range(1, len(bound) - 1)]
    off = []
    for e in mids:
        m = defect(e)[0]
        pred = np.polyval(P, e) % 1.0
        d = abs(((m - pred + 0.5) % 1.0) - 0.5)
        off.append(d)
        rows.append(["between", "", f"{e:.9f}", f"{1 / math.sqrt(-2 * e):.7f}", f"{pred:.7f}", f"{m:.7f}", f"{d:.1e}"])
    bad += say(max(off) < 2e-5, f"between the levels the core's defect is on the Ritz curve through the levels: worst {max(off):.1e} (bar 2e-5), {len(off)} midpoints")
    # 5. the defect is a smooth function of E but the wave at those E is not a level: show the core's defect is not constant
    span = max(unwrap[2:]) - min(unwrap[2:])
    const = max(abs(((defect(e)[0] - np.mean(unwrap[2:]) + 0.5) % 1.0) - 0.5) for e in mids)
    bad += say(const > 20 * max(off), f"control: a constant defect (the mean of levels 3 to {len(bound)}) misses the core's value at the midpoints by {const:.1e}, over 20 times the Ritz curve's {max(off):.1e}")
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["kind", "n", "E", "nu", "mu_level_or_ritz", "mu_core", "difference"])
            w.writerows(rows)
    print("PASS" if not bad else f"{bad} FAILED")
    return bad


# ---------------------------------------------------------------- item 2: the law's two remainders
def inner():
    """ladder_climb and ladder_law_tail, imported with this script's own options hidden from their option parser"""
    sys.path.insert(0, os.path.join(HERE, "..", "inner_conv"))
    saved, sys.argv = sys.argv, sys.argv[:1]
    import ladder_climb as lc  # noqa: E402
    import ladder_law_tail as tail  # noqa: E402

    sys.argv = saved
    if "exe" in KW:
        lc.EXE = os.path.abspath(KW["exe"])
    return lc, tail


def solved():
    """per solution: omega, k, A, ell, half phase minus n (timing remainder in turns, unwrapped), size remainder"""
    lc, tail = inner()
    out = {}
    for n, d in tail.states().items():
        c = tail.conditions(d["k"], d["w"])
        out[n] = dict(w=d["w"], k=d["k"], A=d["A"], l=tail.ell(d["k"], d["w"]), h=c[0] / 2 - n, q=c[1], M=d["M"])
    return out


def table_cmd():
    S = solved()
    rows = [[n, f"{d['w']:.6f}", f"{d['k']:.6f}", f"{d['A']:.6f}", f"{d['l']:.5f}", f"{d['h']:.6f}", f"{d['q']:.6f}"] for n, d in S.items()]
    print("  n   omega      ell       half phase - n    size")
    for r in rows:
        print(f"{r[0]:3d}  {r[1]}  {r[4]}  {r[5]:>10}  {r[6]:>10}")
    hs, qs, ws, ls = (np.array([d[k] for d in S.values()]) for k in "hqwl")
    bad = 0
    for name, y in (("half phase - n", hs), ("size", qs)):
        c = np.polyfit(ls, y, 2)
        rms = np.sqrt(np.mean((np.polyval(c, ls) - y) ** 2))
        print(f"{name}: quadratic in ell (3 numbers) over {len(y)} solutions, rms {rms:.4f}; range {y.min():.3f} to {y.max():.3f}")
    ns = list(S)
    for name, y in (("half phase - n", hs), ("size", qs)):
        errs = []
        for i in range(2, len(ns) - 2):
            if ns[i + 2] - ns[i - 2] != 4:
                continue
            idx = [i - 2, i - 1, i + 1, i + 2]
            errs.append(abs(np.polyval(np.polyfit(ws[idx], y[idx], 3), ws[i]) - y[i]))
        print(f"{name}: leave-one-out error of the cubic through the four nearest solutions (solutions 3 to 48, where the four are consecutive): median {np.median(errs):.2e}, worst {max(errs):.2e}")
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["solution", "omega", "k", "A", "ell", "half_phase_minus_n", "size"])
            w.writerows(rows)
    return bad


def reference(S, W):
    """the solved solutions' (A, ell, half phase - n, size) at omega = W: cubic through the four nearest solutions' values"""
    ns = sorted(S, key=lambda n: abs(S[n]["w"] - W))[:4]
    w = np.array([S[n]["w"] for n in ns])
    return {key: float(np.polyval(np.polyfit(w, [S[n][key] for n in ns], 3), W)) for key in "Alhq"}


def offrun(state, W, out):
    import subprocess
    import tempfile

    lc, tail = inner()
    S = solved()
    ref = reference(S, W)
    m0, j0, a0, w0, Y, Z = lc.read(state)
    J, M = int(KW.get("J", 150)), int(KW.get("M", 17))
    a = a0 * float(KW.get("scale", 0.75))
    Y, Z = (lc.fit(lc.revar(F, a0, a, J), M, J) for F in (Y, Z))
    d = tempfile.mkdtemp()
    state_ = [Y, Z]

    def solve(A, w):
        Y, Z = state_
        q = A / abs(Y[0, 0])
        lc.write(f"{d}/in", M, J, a, w, Y * q, Z * q)
        t = subprocess.run(["nice", "-n", "10", lc.EXE, f"{d}/in", f"{d}/out", "0", "1", KW.get("threads", "2"), "20", "1e-14"], capture_output=True, text=True)
        if t.returncode:
            raise SystemExit(f"solve failed at A {A:.3f}, omega {w:.5f}: {t.stdout.split(chr(10))[-2]}")
        state_[:] = lc.read(f"{d}/out")[4:]
        return [complex(*map(float, x.split()[1:])) for x in t.stdout.splitlines() if x.startswith("g ")][-1]

    A0 = abs(Y[0, 0])
    for w in np.linspace(w0, W, max(2, int(np.ceil(abs(W - w0) / 0.03)) + 1))[1:]:
        solve(A0, w)
    half, step = float(KW.get("half", 0.8)), float(KW.get("step", 0.1))
    grid = ref["A"] + float(KW.get("center", 0.0)) + step * np.arange(-round(half / step), round(half / step) + 1)
    path = [A0 + (grid[0] - A0) * i / max(1, int(np.ceil(abs(grid[0] - A0) / step))) for i in range(1, max(1, int(np.ceil(abs(grid[0] - A0) / step))) + 1)] if abs(grid[0] - A0) > 1e-9 else []
    for A in path:
        solve(A, W)
    rows = []
    for A in grid:
        g = solve(A, W)
        L = float((np.abs(state_[0][0]) ** 2).sum() / 2)
        k = tail.law.brentq(lambda k: tail.law.power(k) - L / W**2, 1e-3, 0.99999)
        lr = np.log(g) - tail.late(k, W, a, J)
        c = tail.conditions(k, W)
        Yc = state_[0]
        js = np.array([j for j in range(J - 1, J - 1 - 75, -3) if j >= 1 and abs(Yc[j + 1, 0]) > np.exp(8)])
        S0 = tail.action(k)[1]
        t, Sj = tail.late(k, W, a, js, at=True, top=3 * S0)
        x = np.array([np.log(tail.unmixed(Yc[j + 1], k, W, s_)) for j, s_ in zip(js, Sj)]) - t
        un = np.unwrap(x.imag) / 2 / np.pi
        rows.append([f"{W:.8f}", J, M, f"{a:.8f}", f"{A:.4f}", f"{k:.8f}", f"{tail.ell(k, W):.6f}", f"{g.real:.10e}", f"{g.imag:.10e}", f"{lr.real:.6f}", f"{lr.imag:.6f}", f"{c[1]:.6f}", f"{c[0] / 2:.6f}", f"{x.real.mean():.6f}", f"{un.mean():.6f}", f"{x.real.std():.6f}", f"{un.std():.6f}", len(js)])
        print(*rows[-1], flush=True)
        with open(out, "w", newline="") as f:
            w_ = csv.writer(f, lineterminator="\n")
            w_.writerow("omega J M a A k ell g_re g_im ln_ratio_re ln_ratio_im size half_phase ln_unmixed turns_unmixed spread_ln spread_turns n_powers".split())
            w_.writerows(rows)
    if "keep" in KW:
        np.savez(KW["keep"], Y=state_[0], Z=state_[1], a=a, w=W, A=grid[-1])
    return 0


def read_rows(path):
    r = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(open(path))]
    return r


def fit_one(rows, lref, half, lines=True, use="mixed"):
    """g/tail = tau(l) + K(l) exp(size + 2 pi i half_phase) over |l - lref| <= half, ln tau and ln K straight lines in l (or constants):
    returns (ln tau, ln K at lref, rms of the log miss, number of rows)"""
    from scipy.optimize import least_squares

    R = [r for r in rows if abs(r["ell"] - lref) <= half]
    if len(R) < (5 if lines else 3):
        return None
    x = np.array([r["ell"] - lref for r in R])
    def value(r):
        if use == "mixed" and r.get("n_powers", 0) >= 8:
            return complex(r["ln_unmixed"], 2 * np.pi * r["turns_unmixed"])
        return complex(r["ln_ratio_re"], r["ln_ratio_im"])

    lg = np.array([value(r) for r in R])
    psi = np.array([r["size"] + 2j * np.pi * r["half_phase"] for r in R])
    o = np.argsort(x)
    a0, b0 = lg[o[0]], lg[o[-1]] - psi[o[-1]]

    def model(p):
        c = lambda i: complex(p[2 * i], p[2 * i + 1])
        a1, b1 = (c(1), c(3)) if lines else (0, 0)
        return np.log(np.exp(c(0) + a1 * x) + np.exp(c(2) + b1 * x + psi))

    def res(p):
        d = model(p) - lg
        d = d.real + 1j * ((d.imag + np.pi) % (2 * np.pi) - np.pi)
        return np.r_[d.real, d.imag]

    best = None
    for da in (0, 0.5, -0.5):
        p0 = [a0.real, a0.imag, 0, 0, b0.real, b0.imag + da, 0, 0]
        r = least_squares(res, p0 if lines else [p0[0], p0[1], 0, 0, p0[4], p0[5], 0, 0], x_scale=1.0)
        if best is None or r.cost < best.cost:
            best = r
    p = best.x
    return complex(p[0], p[1]), complex(p[4], p[5]), float(np.sqrt(2 * best.cost / len(best.fun))), len(R), complex(p[2], p[3]), complex(p[6], p[7])


def miss_from(tau, K):
    """(size*, half-phase* in turns mod 1) where tau + K exp(size + 2 pi i half) = 0"""
    z = tau - K
    return z.real, ((z.imag + np.pi) / (2 * np.pi)) % 1.0


def wrap(x):
    return (x + 0.5) % 1.0 - 0.5


def planted_errors(rows, ref, sigma, seeds=30, seed0=1326):
    """errors (size, half-phase turns) of the fit on made data: tau and K lines from the real fit of these rows, the zero put at the solved pair `ref`, complex noise of rms sigma in ln g"""
    r0 = fit_one(rows, ref["l"], 0.5, True)
    if r0 is None:
        return np.zeros((0, 2))
    lt, lk, rms, n, a1, b1 = r0
    x = np.array([r["ell"] - ref["l"] for r in rows])
    psi = np.array([r["size"] + 2j * np.pi * r["half_phase"] for r in rows])
    psi_ref = ref["q"] + 2j * np.pi * ref["h"]
    rng = np.random.default_rng(seed0)
    errs = []
    for _ in range(seeds):
        G = np.exp(lt + a1 * x) + np.exp(lt - psi_ref + 1j * np.pi + b1 * x + psi)
        lg = np.log(G) + sigma * (rng.standard_normal(len(G)) + 1j * rng.standard_normal(len(G)))
        pr = [dict(r, ln_ratio_re=v.real, ln_ratio_im=v.imag, n_powers=0) for r, v in zip(rows, lg)]
        got = fit_one(pr, ref["l"], 0.5, True)
        if got is not None:
            q, h = miss_from(got[0], got[1])
            errs.append((q - ref["q"], wrap(h - ref["h"])))
    return np.array(errs)


def offplant_cmd(files):
    """planted truth for offfit: g/tail = tau + K exp(psi) is made with a known zero at the solved pair of each file's omega (tau and K slopes from the real fit), noise of the size the
    real fits show, on the A grid of the real file; the same fit must give the zero back.  The error at the midpoints says what offfit can resolve"""
    S = solved()
    out = []
    for f in files:
        rows = read_rows(f)
        W = rows[0]["omega"]
        ref = reference(S, W)
        for sigma in (0.0, 0.1, 0.35):
            e = planted_errors(rows, ref, sigma)
            if not len(e):
                continue
            out.append((W, sigma, float(np.abs(e[:, 0]).max()), float(np.abs(e[:, 1]).max()), float(np.median(np.abs(e[:, 0]))), float(np.median(np.abs(e[:, 1])))))
            print(f"omega {W:.5f}  noise in ln g {sigma:.2f}: worst of 30 seeds, size {out[-1][2]:.3f}, half-phase {out[-1][3]:.4f}; median {out[-1][4]:.3f}, {out[-1][5]:.4f}")
    bad = 0
    z = [o for o in out if o[1] == 0.0]
    bad += say(bool(z) and all(o[2] < 1e-3 and o[3] < 1e-4 for o in z), "no noise: the planted zero comes back to 1e-3 and 1e-4 turn")
    nz = [o for o in out if o[1] == 0.35]
    print(f"with the noise of the real fits (0.35 in ln g): worst size error {max(o[2] for o in nz):.3f}, worst half-phase error {max(o[3] for o in nz):.4f} turn")
    print("PASS" if not bad else f"{bad} FAILED")
    return bad


def offfit_cmd(files):
    S = solved()
    sols = {n: d["w"] for n, d in S.items()}
    out, bad = [], 0
    print("omega     ell_sol  window lines  data   rows  rms    size*    half*     |  solved: size   half-n   |  miss: size   half (turns)")
    for f in files:
        rows = read_rows(f)
        W = rows[0]["omega"]
        ref = reference(S, W)
        outs = []
        for use in ("mixed", "raw"):
            for half in (0.25, 0.35, 0.5):
                for lines in (True, False):
                    r = fit_one(rows, ref["l"], half, lines, use)
                    if r is None:
                        continue
                    q, h = miss_from(r[0], r[1])
                    outs.append((q, h, half, lines, r[2], r[3], r[0], r[1], use))
        qs = np.array([o[0] for o in outs])
        hs = np.array([wrap(o[1] - ref["h"]) for o in outs])
        # in-between: the solved values at W by the cubic through the four nearest solutions
        ws = sorted(S[n]["w"] for n in S)
        gap = min(abs(W - w_) for w_ in ws)
        if MUT == "shift":
            n0 = min(S, key=lambda n: abs(S[n]["w"] - W))
            ref = reference(S, W + S[min(n0 + 10, max(S))]["w"] - S[n0]["w"])
            hs = np.array([wrap(o[1] - ref["h"]) for o in outs])
        dq, dh = float(np.median(qs) - ref["q"]), float(np.median(hs))
        spq, sph = float(qs.max() - qs.min()), float(hs.max() - hs.min())
        for o in outs:
            print(f"{W:.5f}  {ref['l']:.4f}  {o[2]:.2f}  {str(o[3]):5s}  {o[8]:5s}  {o[5]:3d}  {o[4]:.3f}  {o[0]:+.4f}  {o[1]:.4f}")
        lt = np.array([o[6].real for o in outs]); tt = np.array([wrap(o[6].imag / 2 / np.pi) for o in outs])
        lk = np.array([o[7].real for o in outs]); tk = np.array([wrap(o[7].imag / 2 / np.pi) for o in outs])
        out.append(dict(lt=float(np.median(lt)), tt=float(np.median(tt)), lk=float(np.median(lk)), tk=float(np.median(tk)), W=W, gap=gap, dq=dq, dh=dh, spq=spq, sph=sph, q=float(np.median(qs)), h=float(np.median(hs)) + ref["h"], refq=ref["q"], refh=ref["h"], solved=gap < 1e-5))
        print(f"     tau: ln|tau| {np.median(lt):+.3f} turns {np.median(tt):+.4f};  K: ln|K| {np.median(lk):+.3f} turns {np.median(tk):+.4f}")
        print(f"  => omega {W:.5f} ({'a solution' if gap < 1e-5 else 'between solutions'}): size* {np.median(qs):+.4f} (solved {ref['q']:+.4f}, miss {dq:+.4f}, spread {spq:.4f}); half* misses by {dh:+.4f} turns (spread {sph:.4f})")
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as fh:
            w_ = csv.writer(fh, lineterminator="\n")
            w_.writerow("omega at_solution size_fit size_solved size_miss size_spread half_fit half_solved half_miss half_spread ln_abs_tau turns_tau ln_abs_K turns_K".split())
            for o in out:
                w_.writerow([f"{o['W']:.6f}", int(o["solved"]), f"{o['q']:.4f}", f"{o['refq']:.4f}", f"{o['dq']:+.4f}", f"{o['spq']:.4f}", f"{o['h']:.4f}", f"{o['refh']:.4f}", f"{o['dh']:+.4f}", f"{o['sph']:.4f}", f"{o['lt']:+.4f}", f"{o['tt']:+.4f}", f"{o['lk']:+.4f}", f"{o['tk']:+.4f}"])
    ctl = [o for o in out if o["solved"]]
    mid = [o for o in out if not o["solved"]]
    bq = max([0.15] + [2 * abs(o["dq"]) for o in ctl])
    bh = max([0.03] + [2 * abs(o["dh"]) for o in ctl])
    print(f"bars written before the run: controls {len(ctl)}: size within 0.15, half-phase within 0.03; midpoints {len(mid)}: size within {bq:.3f}, half-phase within {bh:.3f}")
    for o in ctl:
        bad += say(abs(o["dq"]) < 0.15 and abs(o["dh"]) < 0.03, f"control omega {o['W']:.5f}: size miss {o['dq']:+.3f}, half-phase miss {o['dh']:+.4f}")
    missed = outside = 0
    for o, f in [(o, f) for f, o in zip(files, out) if not o["solved"]]:
        rows = read_rows(f)
        e = planted_errors(rows, reference(S, o["W"]), 0.35)
        pq, ph = (float(np.quantile(np.abs(e[:, 0]), 0.95)), float(np.quantile(np.abs(e[:, 1]), 0.95))) if len(e) else (np.inf, np.inf)
        reg = abs(o["dq"]) < bq and abs(o["dh"]) < bh
        missed += not reg
        res = abs(o["dq"]) < max(bq, pq) and abs(o["dh"]) < max(bh, ph)
        print(f"     midpoint omega {o['W']:.5f}: registered bar {'met' if reg else 'MISSED'}; planted noise 0.35 gives a 95% error of {pq:.3f} and {ph:.4f} turn")
        outside += not res
        print(f"     finding: midpoint omega {o['W']:.5f}: size miss {o['dq']:+.3f}, half-phase miss {o['dh']:+.4f}: " + ("inside" if res else "OUTSIDE") + " the registered bar or the planted-noise error")
    print(f"registered bars missed at {missed} of {len(mid)} midpoints; outside the planted-noise error at {outside} of {len(mid)} (findings, not part of the exit code: the exit code is the controls and the planted truth)")
    pl = [planted_errors(read_rows(f), reference(S, o["W"]), 0.0) for f, o in zip(files, out) if o["solved"]]
    bad += say(bool(pl) and all(len(e) and np.abs(e).max() < 1e-3 for e in pl), "planted truth without noise: the fit returns the planted zero to 1e-3 at every control's grid")
    print("PASS" if not bad else f"{bad} FAILED")
    return bad


# ---------------------------------------------------------------- item 5: what kind of equation the test field obeys
def light_cmd():
    """sympy: (1) the test field of mode_field.py after eliminating Q; (2) the wave equation at finite n and its scaling v = V/n"""
    import sympy as sp

    bad = 0
    tau, u = sp.symbols("tau u", real=True)
    chi, c, Y = sp.Function("chi")(tau, u), sp.Function("c")(u), sp.Function("Y")(u)
    D1 = lambda f: sp.diff(f, tau) + 2 * u * sp.diff(f, u)
    # the system of mode_field.py, d/dtau standing for lam + i mu omega: D1 chi = c Q and (D1 + 1) Q = 2 c chi_u
    Q = D1(chi) / c
    eq = sp.expand((D1(Q) + Q - (2 if MUT != "wave" else 0) * c * sp.diff(chi, u)) * c)
    A, B, C = (eq.coeff(sp.Derivative(chi, *args)) for args in ((tau, 2), (tau, u), (u, 2)))
    disc = sp.simplify(B**2 - 4 * A * C)
    print("after eliminating Q, times c: the second derivatives of chi are", sp.simplify(A), "d_tt,", sp.simplify(B), "d_tu,", sp.simplify(C), "d_uu; discriminant B^2 - 4AC =", disc)
    bad += say(disc == 0 and A == 1, "the second-order part is (d_tau + 2 u d_u)^2: discriminant zero, one repeated characteristic direction (parabolic), tau-tau coefficient 1")
    bad += say(sp.simplify(D1(u * sp.exp(-2 * tau))) == 0, "s = u exp(-2 tau) is constant along d_tau + 2 u d_u, so that operator is d_tau at fixed s")
    cu = sp.diff(c, u)
    D = sp.expand(D1(D1(chi)) + (1 - 2 * u * cu / c) * D1(chi) - 2 * c**2 * sp.diff(chi, u))
    bad += say(sp.simplify(eq - D) == 0, "the eliminated equation is D1 D1 chi + (1 - 2 u c_u/c) D1 chi = 2 c^2 chi_u: second derivative along the flow, first derivative in u (c_u/c = Y^2/4 gives 1 - u Y^2/2)")
    # finite n: the wave equation for ds^2 = -2 f du dv + r^2 dOmega_n
    uu, vv, n = sp.symbols("u v n", positive=True)
    f, r, ph = sp.Function("f")(uu, vv), sp.Function("r")(uu, vv), sp.Function("phi")(uu, vv)
    sqrtg = f * r**n
    box = -(sp.diff(r**n * sp.diff(ph, vv), uu) + sp.diff(r**n * sp.diff(ph, uu), vv)) / sqrtg
    want = -(2 * sp.diff(ph, uu, vv) + n / r * (sp.diff(r, uu) * sp.diff(ph, vv) + sp.diff(r, vv) * sp.diff(ph, uu))) / f
    bad += say(sp.simplify(sp.expand(box - want)) == 0, "finite n: box phi = -(2 phi_uv + (n/r)(r_u phi_v + r_v phi_u))/f, two families of cones u, v = const (symbol xi_u xi_v)")
    V = sp.symbols("V", positive=True)
    rs, phs = sp.Function("r")(uu, V), sp.Function("phi")(uu, V)
    sc = 2 * sp.diff(phs, uu, V) * n + n / rs * (sp.diff(rs, uu) * n * sp.diff(phs, V) + n * sp.diff(rs, V) * sp.diff(phs, uu))
    sc = sp.expand(sc / n**2)
    coef2, coef1 = sp.diff(sc, sp.Derivative(phs, uu, V)), sp.diff(sc, sp.Derivative(phs, V))
    print("with v = V/n and dividing by n^2: coefficient of phi_uV", coef2, "; of phi_V", sp.simplify(coef1))
    bad += say(sp.simplify(coef2 - 2 / n) == 0 and sp.simplify(coef1 - sp.diff(rs, uu) / rs) == 0, "v = V/n: the cross derivative comes with 2/n against order-1 first-order terms: the two cone families merge as n grows")
    print("PASS" if not bad else f"{bad} FAILED")
    return bad


# ---------------------------------------------------------------- item 4: the chain
def chain_data():
    """{k: (omega, theta, dots)} for solutions 4 to 11 (chain_bend.chains) and 12, 15 (chain_high.csv); dots are rates L, slowest first"""
    sys.path.insert(0, HERE)
    saved, sys.argv = sys.argv, sys.argv[:1]
    import chain_bend as CB  # noqa: E402

    sys.argv = saved
    lc, tail = inner()
    S = solved()
    out = {}
    for k, (w, dots) in CB.chains().items():
        out[k] = (w, math.atanh(S[k]["k"]), list(dots))
    rows = list(csv.DictReader(open(os.path.join(HERE, "chain_high.csv"))))
    for k in (12, 15):
        d, seen = [], set()
        for r in rows:
            if int(r["solution"]) == k and r["pair"] not in seen:
                seen.add(r["pair"])
                d.append(complex(float(r["rate"]), float(r["swing"])))
        out[k] = (S[k]["w"], math.atanh(S[k]["k"]), d)
    return CB, out


XCUT = float(KW.get("xcut", 5.0))


def dlnA_cut(CB, lam, g, xcut=None):
    """d ln I_-(lam, 2)/d lam on the limit's grid up to X = xcut.  Beyond X = 4 the grid's dG is rounding noise (5.6e-13 at X = 8) that exp((lam - 2) X) amplifies at the high dots"""
    xcut = XCUT if xcut is None else xcut
    dG, ls = g[-1]
    m = CB.E.X <= xcut
    e = np.exp((lam - 2) * ls[m]) * dG[m]
    return np.sum(ls[m] * e) / np.sum(e)


def chain_cmd():
    CB, data = chain_data()
    bad = 0
    rows = []
    sgn = -1 if MUT == "conj" else 1
    print(f"limit's grid cut at X <= {XCUT}")
    print("sol  omega   dots  slope per dot: Im T meas, Im T limit, Im sum  | Re T meas, Re T limit | |Im lim|/|Im meas| - 1   per-dot phase of the limit (1 wanted)   how far from a mirror, worst dot, % of the stored spread")
    out = {}
    for k in sorted(data):
        if k < 5:
            continue
        w, th, dots = data[k]
        _, _, g = CB.pieces_at(w, th)
        n = len(dots)
        Tm = CB.delay(dots)
        Tl = sgn * np.array([-dlnA_cut(CB, z, g) + math.log(w / 2) - 1j * math.pi / 2 for z in dots])
        if MUT == "mirror":
            Tl = Tl.real + 1j * (2 * Tm.imag.mean() - Tm.imag)
        sl = lambda f: float(np.polyfit(np.arange(n), f, 1)[0])
        d = dict(k=k, w=w, n=n, mi=sl(Tm.imag), li=sl(Tl.imag), si=sl(Tm.imag + Tl.imag), mr=sl(Tm.real), lr=sl(Tl.real))
        both = Tm.imag + Tl.imag
        d["sh"] = 100 * float(np.max(np.abs(both - both.mean())) / np.ptp(Tm.imag))
        pd = CB.per_dot(dots, g, math.log(w / 2) - 1j * math.pi / 2)
        d["pd"] = complex(pd.mean())
        out[k] = d
        print(f"{k:3d}  {w:.4f}  {n:3d}   {d['mi']:+.4f}  {d['li']:+.4f}  {d['si']:+.4f}   | {d['mr']:+.4f}  {d['lr']:+.4f} |  {abs(d['li'] / d['mi']) - 1:+.3f}   {d['pd']:.3f}   {d['sh']:.0f}%")
        for m in range(n):
            rows.append([k, m + 1, f"{dots[m].real:.6f}", f"{dots[m].imag:.6f}", f"{Tm[m].real:.4f}", f"{Tm[m].imag:.4f}", f"{Tl[m].real:.4f}", f"{Tl[m].imag:.4f}"])
    # the limit row's phase for continuous L: Phi(L) = ln rho, rho = -T(L)/A(L) = e^{i pi}... roots at Phi = 2 pi i m; solution 11, from 0.4 steps before the first dot to 1.4 steps after the last
    w, th, dots = data[11]
    _, _, g = CB.pieces_at(w, th)
    dG, ls = g[-1]
    mk = CB.E.X <= XCUT
    Alog = lambda lam: np.log(w * w / 4 * 0.02 * np.sum(np.exp((lam - 2) * ls[mk]) * dG[mk]))
    c_lim = math.log(w / 2) - 1j * math.pi / 2
    step = (dots[-1] - dots[0]) / (len(dots) - 1)
    path = [dots[0] + step * t for t in np.arange(-1.6, len(dots) - 1 + 1.61, 0.1)]
    ln_rho = np.array([c_lim * z - Alog(z) for z in path])
    ln_rho = ln_rho.real + 1j * np.unwrap(ln_rho.imag)
    Tpath = np.array([-dlnA_cut(CB, z, g) + c_lim for z in path])
    prow = []
    for t, z, f, T in zip(np.arange(-1.6, len(dots) - 1 + 1.61, 0.1), path, ln_rho, Tpath):
        prow.append([f"{t + 1:.2f}", f"{z.real:.5f}", f"{z.imag:.5f}", f"{f.real:.5f}", f"{(f.imag) / 2 / np.pi:.5f}", f"{T.real:.4f}", f"{T.imag:.4f}"])
    inside = [r for r in prow if 0.99 <= float(r[0]) <= len(dots) + 0.01]
    pick = lambda m: Tpath[int(np.argmin([abs(float(r[0]) - m) for r in prow]))]
    print(f"solution 11, the limit row's phase on the line through the dots: T = dPhi/dL at m = -0.6, 1, {len(dots)}, {len(dots) + 1.6:.1f}: " + ", ".join(f"{pick(m):.3f}" for m in (-0.6, 1, len(dots), len(dots) + 1.6)) + "  (beyond the last dot the grid's cut at X = 5 sets the value: not a result)")
    if "phase_csv" in KW:
        with open(KW["phase_csv"], "w", newline="") as f:
            w_ = csv.writer(f, lineterminator="\n")
            w_.writerow("m L_re L_im ln_rho_re turns_ln_rho T_limit_re T_limit_im".split())
            w_.writerows(prow)
    s7 = [out[k] for k in (7, 8, 9, 10, 11)]
    s12 = [out[k] for k in (12, 15)]
    bad += say(all(d["mi"] < 0 < d["li"] and abs(d["si"]) < 0.1 * abs(d["mi"]) for d in s12), "the same for solutions 12 and 15 (looked at last; the 15's pair 7 is taken once, at the first of its two rates): sign wrong, sum flat")
    bad += say(all(d["mi"] < 0 < d["li"] for d in s7), "Im T falls along the stored chains and rises along the limit's: the sign is wrong, solutions 7 to 11 (the finding; a limit with the right sign fails this line)")
    bad += say(all(abs(abs(d["li"] / d["mi"]) - 1) < 0.2 for d in s7), "but the size is right: |slope of Im T limit| within 20% of the measured one, solutions 7 to 11 (bar written before the run: 20%)")
    bad += say(all(abs(d["si"]) < 0.1 * abs(d["mi"]) for d in s7), "and Im T measured + Im T limit is flat along the chain: its slope is under 10% of the measured one, solutions 7 to 11")
    bad += say(out[11]["sh"] > 30 and out[15]["sh"] > 30, "the average slopes cancel but the shapes differ: dot by dot the sum strays from a constant by over 30% of the stored spread at solutions 11 and 15 (a true mirror gives 0 and fails this line)")
    print("item 4's criterion (sign right and within 20% for solutions 7 to 11): " + ("met" if all(d["mi"] * d["li"] > 0 and abs(d["li"] / d["mi"] - 1) < 0.2 for d in s7) else "NOT met"))
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f:
            w_ = csv.writer(f, lineterminator="\n")
            w_.writerow("solution dot L_re L_im T_dots_re T_dots_im T_limit_re T_limit_im".split())
            w_.writerows(rows)
    print("PASS" if not bad else f"{bad} FAILED")
    return bad


def profile_cmd(path):
    """item 3: g's late coefficients over the tail's leading part, power by power, from a held solve below the solution (the tail leads there).
    Power j is carried by S near S_peak(j); the ratio at j is the tail's own factor built up to that S"""
    lc, tail = inner()
    z = np.load(path)
    Y, a, w = z["Y"], float(z["a"]), float(z["w"])
    J = len(Y) - 1
    L = float((np.abs(Y[0]) ** 2).sum() / 2)
    k = tail.law.brentq(lambda k: tail.law.power(k) - L / w**2, 1e-3, 0.99999)
    S0 = tail.action(k)[1]
    js = np.arange(20, J - 1, 3)
    t, S = tail.late(k, w, a, js, at=True, top=3 * S0)
    u = np.array([np.log(tail.unmixed(Y[j + 1], k, w, s)) for j, s in zip(js, S)]) - t
    rows = [[int(j), f"{s / S0:.4f}", f"{x.real:.4f}", f"{x.imag / 2 / np.pi:.4f}"] for j, s, x in zip(js, S, u) if s < 2.9 * S0 and j >= 120]
    print(f"omega {w:.5f}, k {k:.5f}, ell {tail.ell(k, w):.4f}, J {J}: ln|g_j / tail_j| and its turns against the S that power j sees")
    for r in rows[:: max(1, len(rows) // 24)]:
        print("  j %4d  S/S0 %7s   ln %9s  turns %8s" % tuple(r))
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f:
            w_ = csv.writer(f, lineterminator="\n")
            w_.writerow(["j", "S_over_S0", "ln_abs_ratio", "turns_ratio"])
            w_.writerows(rows)
    return 0


def split_cmd():
    """item 3: the miss at the solutions where the two-source balance has been read (data/ladder_law_parts_at_solutions.csv): the tail's own factor tau (S > 0 out to the cone),
    and the source K born at the center's zigzag S = -S0.  -tau = K exp(size + 2 pi i half phase), so size miss = ln|tau| - ln|K| and half phase miss = 1/2 + turns(tau) - turns(K) (mod 1)"""
    lc, tail = inner()
    S = solved()
    rows = list(csv.DictReader(open(os.path.join(HERE, "..", "inner_conv", "data", "ladder_law_parts_at_solutions.csv"))))
    res = list(csv.DictReader(open(os.path.join(HERE, "..", "inner_conv", "data", "ladder_law_resonance.csv"))))
    from scipy.interpolate import CubicSpline

    wr = np.array([float(r["omega"]) for r in res])
    rho = CubicSpline(wr, [complex(float(r["re_rho"]), float(r["im_rho"])) for r in res])
    out = []
    print("n   omega   size miss q = ln|tau| - ln|K|   [tail ln|tau| | center -ln|K|]   half-phase miss mod 1 = 1/2 + t(tau) - t(K)   [tail t(tau) | center 1/2 - t(K)]   first order alpha^2 rho(omega)  vs ln tau")
    for r in rows:
        n = int(r["solution"])
        d = S[n]
        lt, tt = float(r["ln_factor"]) + (0.1 if MUT == "tail" else 0), float(r["turns_of_factor"])
        lk, tk = float(r["ln_K"]), float(r["turns_of_K"])
        ft = lt - lk
        h = (0.5 + tt - tk) % 1.0
        hh = d["h"] % 1.0
        a2 = (1 - d["k"]) / (1 + d["k"])
        pred = a2 * complex(rho(d["w"])) if 2 <= d["w"] <= 28 else complex("nan")
        meas = complex(lt, 2 * np.pi * tt)
        out.append(dict(n=n, w=d["w"], q=d["q"], ft=ft, lt=lt, lk=lk, h=hh, hs=h, tt=tt, tk=tk, pred=pred, meas=meas))
        print(f"{n:3d} {d['w']:.4f}  {d['q']:+.3f}  = {ft:+.3f}   [{lt:+.3f} | {-lk:+.3f}]    {hh:.4f} (balance {h:.4f})   [{tt:+.4f} | {0.5 - tk:+.4f}]    {pred:.2f}  vs  {meas:.2f}")
    bad = 0
    bad += say(all(abs(o["q"] - o["ft"]) < 0.02 for o in out), "the balance holds: ln|tau| - ln|K| is the size condition's value at every solution read (bar 0.02; K was read from it, so this checks the table, not the law)")
    bad += say(all(abs(((o["h"] - o["hs"] + 0.5) % 1) - 0.5) < 0.01 for o in out), "and the half-phase balance holds to 0.01 turn")
    late = [o for o in out if o["n"] >= 12]
    dq, dlt, dlk = late[-1]["q"] - late[0]["q"], late[-1]["lt"] - late[0]["lt"], -(late[-1]["lk"] - late[0]["lk"])
    dh = late[-1]["h"] - late[0]["h"]
    dtt, dtk = late[-1]["tt"] - late[0]["tt"], -(late[-1]["tk"] - late[0]["tk"])
    print(f"solutions {late[0]['n']} to {late[-1]['n']}: the size miss changes by {dq:+.3f}, of which the tail's {dlt:+.3f} and the center's {dlk:+.3f}; the half-phase miss changes by {dh:+.4f} turns, of which the tail's {dtt:+.4f} and the center's {dtk:+.4f}")
    bad += say(abs(dlk) > 3 * abs(dlt) and abs(dtt) > 3 * abs(dtk), "the size miss changes with the center's source and the timing miss with the tail's factor: each by more than 3 times the other region (the finding; the idea of one region fails if it holds)")
    err = [abs(o["pred"] - o["meas"]) / abs(o["meas"]) for o in out if o["pred"] == o["pred"]]
    print(f"first order in alpha^2 (rho from the equations' own recursion, no fitted number) against the measured ln tau: relative miss {min(err):.2f} to {max(err):.2f}")
    bad += say(min(err) > 0.1, "the first order of the tail's factor does not give ln tau at alpha^2 ~ 0.9 (no solution within 10%; a statement of the miss)")
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f:
            w_ = csv.writer(f, lineterminator="\n")
            w_.writerow("solution omega size_miss ln_abs_tau minus_ln_abs_K half_phase_miss turns_tau half_minus_turns_K re_alpha2_rho im_alpha2_rho re_ln_tau im_ln_tau".split())
            for o in out:
                w_.writerow([o["n"], f"{o['w']:.6f}", f"{o['q']:.4f}", f"{o['lt']:.4f}", f"{-o['lk']:.4f}", f"{o['h']:.4f}", f"{o['tt']:.4f}", f"{0.5 - o['tk']:.4f}", f"{o['pred'].real:.3f}", f"{o['pred'].imag:.3f}", f"{o['meas'].real:.3f}", f"{o['meas'].imag:.3f}"])
    print("PASS" if not bad else f"{bad} FAILED")
    return bad


# ---------------------------------------------------------------- item 6: the graph
def svg_cmd(table, off, chain, dst):
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
    import data_graphs as G  # noqa: E402

    T = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(table))]
    O = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(off))]
    C = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(chain))]
    w = np.array([r["omega"] for r in T])
    anchors = [G.SERIES[i] for i in (6, 0, 2, 3, 1, 7)]
    rgb = lambda c: [int(c[i:i + 2], 16) for i in (1, 3, 5)]

    def ramp(t):
        t = min(max(t, 0), 1) * (len(anchors) - 1)
        a = min(int(t), len(anchors) - 2)
        col = "#%02x%02x%02x" % tuple(round(u + (t - a) * (v - u)) for u, v in zip(rgb(anchors[a]), rgb(anchors[a + 1])))
        G.DARK.setdefault(col, col)
        return col

    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "The period law's two misses, solved and between the solutions; the chain's bend", "Big dots: solved solutions 1 to 100. Lines: a smooth curve through them. Diamonds: solves held at a frequency, with their error.")
    for pan, (key, label, lo, hi, okey, skey) in enumerate((("half_phase_minus_n", "timing miss: half phase - n (turns)", -1.75, -1.0, "half_fit", "half_spread"), ("size", "size miss: omega^2 Re E + pi omega / 2", -9.2, -2.5, "size_fit", "size_spread"))):
        X, Yp = G.axes(svg, 80, y + 6, 860, 190, (3, 16), (lo, hi), "frequency omega of the solution", label, xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        ys = np.array([r[key] for r in T])
        ell = np.array([r["ell"] for r in T])
        from scipy.interpolate import CubicSpline

        grid = np.linspace(w.min(), w.max(), 300)
        svg.add(f'<polyline fill="none" stroke="{G.INK_SOFT}" stroke-width="1.8" points="' + " ".join(f"{X(a):.1f},{Yp(b):.1f}" for a, b in zip(grid, CubicSpline(w, ys)(grid))) + '"/>')
        for r in T:
            col = ramp((r["omega"] - w.min()) / (w.max() - w.min()))
            svg.add(f'<circle cx="{X(r["omega"]):.1f}" cy="{Yp(r[key]):.1f}" r="5.2" fill="{col}" stroke="{G.SURFACE}" stroke-width="1.2"><title>solution {int(r["solution"])}, omega {r["omega"]:.4f}: {r[key]:.4f}</title></circle>')
        for r in O:
            v = r["half_solved"] + r["half_miss"] if pan == 0 else r["size_fit"]
            sp = r[skey]
            svg.line(X(r["omega"]), Yp(v - sp), X(r["omega"]), Yp(v + sp), G.INK, 1.5)
            x0, y0, rr = X(r["omega"]), Yp(v), 7
            fill = G.INK if r["at_solution"] else G.SERIES[1]
            svg.add(f'<path d="M{x0:.1f} {y0 - rr:.1f}L{x0 + rr:.1f} {y0:.1f}L{x0:.1f} {y0 + rr:.1f}L{x0 - rr:.1f} {y0:.1f}Z" fill="{fill}" stroke="{G.SURFACE}" stroke-width="1.5"><title>omega {r["omega"]:.4f}: {v:.4f} ({"at a solution" if r["at_solution"] else "between solutions"})</title></path>')
        y += 250
    kx, ky = 100, y - 190
    svg.add(f'<path d="M{kx} {ky - 6}L{kx + 6} {ky}L{kx} {ky + 6}L{kx - 6} {ky}Z" fill="{G.INK}"/>'); svg.text(kx + 14, ky + 4, "held solves at a solution's omega (control)", size=12, fill=G.INK)
    svg.add(f'<path d="M{kx} {ky + 16}L{kx + 6} {ky + 22}L{kx} {ky + 28}L{kx - 6} {ky + 22}Z" fill="{G.SERIES[1]}"/>'); svg.text(kx + 14, ky + 26, "held solves between two solutions", size=12, fill=G.INK)
    y = G.caption(svg, 16, y + 10, "The bend of the growing-rate chain: Im T per dot, minus its mean", "Dots: T = 2 pi i / (dL/dm) of the stored rates. Curves: calculated from the center alone, solutions 7 to 11. They rise where the dots fall, and in another shape.")
    ks = sorted({int(r["solution"]) for r in C if 7 <= r["solution"] <= 11})
    X, Yp = G.axes(svg, 80, y + 6, 860, 190, (0.5, 10.5), (-0.16, 0.12), "dot number m along the chain", "Im T - its mean", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for k in ks:
        col = ramp((k - 7) / 4)
        rows = [r for r in C if int(r["solution"]) == k]
        m = np.array([r["dot"] for r in rows])
        for key, big in (("T_limit_im", False), ("T_dots_im", True)):
            v = np.array([r[key] for r in rows])
            v = v - v.mean()
            if not big:
                svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="1.8" points="' + " ".join(f"{X(a):.1f},{Yp(b):.1f}" for a, b in zip(m, v)) + '"/>')
            else:
                for a, b in zip(m, v):
                    svg.add(f'<circle cx="{X(a):.1f}" cy="{Yp(b):.1f}" r="5.2" fill="{col}" stroke="{G.SURFACE}" stroke-width="1.2"><title>solution {k}, dot {int(a)}: {b:+.4f}</title></circle>')
        svg.text(X(m[-1]) + 11, Yp(rows[-1]["T_dots_im"] - np.mean([r["T_dots_im"] for r in rows])) + 4, str(k), size=12, fill=col, weight=700)
    h = G.footnote(svg, ["center_shift.py; tables center_shift_table.csv, center_shift_off.csv, center_shift_chain.csv"], None, [], y + 235, "https://github.com/nmoinvaz/choptuik-large-d")
    open(dst, "w").write(svg.finish(h))
    print("wrote", dst)
    return 0


def check_cmd(raw=None):
    """runs every command plain (must exit 0) and with each mutation (must exit 1); offfit only with RAW, the folder of the held solves"""
    import subprocess

    plan = [("plant", []), ("plant", ["--mutate=core"]), ("plant", ["--mutate=norm"]), ("plant", ["--mutate=levels"]), ("light", []), ("light", ["--mutate=wave"]), ("chain", []), ("chain", ["--mutate=conj"]), ("chain", ["--mutate=mirror"]),
            ("split", []), ("split", ["--mutate=tail"]), ("table", [])]
    if raw:
        fs = sorted(os.path.join(raw, f) for f in os.listdir(raw) if f.startswith("off_w") and f.endswith(".csv"))
        plan += [("offfit", fs), ("offfit", fs + ["--mutate=shift"])]
    bad = 0
    for cmd, extra in plan:
        mut = any(x.startswith("--mutate") for x in extra)
        r = subprocess.run([sys.executable, os.path.abspath(__file__), cmd] + extra, capture_output=True, text=True)
        want = 1 if mut else 0
        bad += say(r.returncode == want, f"{cmd} {' '.join(x for x in extra if x.startswith('--'))}: exit {r.returncode} (wanted {want})")
    print("PASS" if not bad else f"{bad} FAILED")
    return bad


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else "plant"
    if cmd == "check":
        sys.exit(int(bool(check_cmd(ARGS[1] if len(ARGS) > 1 else None))))
    if cmd == "svg":
        sys.exit(svg_cmd(*ARGS[1:5]))
    if cmd == "profile":
        sys.exit(profile_cmd(ARGS[1]))
    if cmd == "offplant":
        sys.exit(int(bool(offplant_cmd(ARGS[1:]))))
    if cmd == "offfit":
        sys.exit(int(bool(offfit_cmd(ARGS[1:]))))
    if cmd == "offrun":
        sys.exit(offrun(ARGS[1], float(ARGS[2]), ARGS[3]))
    sys.exit(int(bool({"plant": plant_cmd, "table": table_cmd, "light": light_cmd, "split": split_cmd, "chain": chain_cmd}[cmd]())))
