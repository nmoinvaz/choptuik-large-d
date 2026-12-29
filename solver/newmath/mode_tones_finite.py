#!/usr/bin/env python3
"""mode_tones_finite.py: the tones of the echo-averaged background at finite D (#1326; notes/MODE_TONES_FINITE_D.md).

The averaged equation is that of a scalar test field on the background (l = 0 of mode_tensor.py), with the echo mean c0 of c, at e = 1/(D - 2):
    (lam' + 2 theta) chi = c0 Q,   (lam' + 1 + 2 theta) Q = (1 + e (2 theta + 1)) 2 c0 chi_u,        L = 2 + lam' - i omega,
on the powers of v = u/(u + a), theta = u d/du. At e = 0 it is the equation of mode_tones.py. The harmonics 2d of c couple the families of the tone.

    mode_tones_finite.py tones STATE... [--J=60 --K=6 --D=D --tol=3e-3]      per state: averaged tones, second-order tone of the first pair, harmonic stack
    mode_tones_finite.py check [--states=DIR --J=60]                            checks and controls; exit 1 when one fails
    mode_tones_finite.py forecast [--solutions=234 --J=60 --K=6 --procs=3 --keep=1]
                                                                                 mode_tones_finite_forecast.csv: one row per state of chain_finite_rates.csv, written before the scoring, by
                                                                                 --solutions=234 --J=60, then --solutions=56 --J=90 --keep=1, then --solutions=456 --J=120 --keep=1
                                                                                 (--keep=1 leaves the rows of the other solutions); dmean_J12 and dsq_J12 are the changes from J - 12
    mode_tones_finite.py score                                                   mode_tones_finite_table.csv: forecast against the solved rows of chain_finite_rates.csv / chain_finite_pairs.csv
    mode_tones_finite.py forms [--states=DIR_INF]                                mode_tones_finite_forms.csv: the growth of dot 1 at D = inf against 1/k and 1/omega^2, fitted on solutions 4-8
    mode_tones_finite.py slopes                                                  mode_tones_finite_slopes.csv: dX/de between the two largest-D rows of the table
    mode_tones_finite.py twin [--solutions=23456 --maxd=1e-3]                    mode_tones_finite_twin.csv: the first pair's 2 x 2 block with its twin, and the chain of dots
    mode_tones_finite.py twin_dots [--solutions=2,...,10 --states=DIR_INF]       mode_tones_finite_twin_dots.csv: the same per dot, at D = inf (states of ~/Source/out-fintones/states_inf)
    mode_tones_finite.py high [--ks=10,20 --xs=0.1,0.2,0.3,0.35,0.4 --Jk=14 --arb=1 --x0=0.001 --out=FILE]
                                                                                 mode_tones_finite_high.csv and _high_fits.csv: the first dot of c0 of the limit curve alone, no stored state
                                                                                 (float64 up to k 10; --arb=1 adds the arb eigenvalues for larger k, slow); the fits in 1/k and 1/omega^2
    mode_tones_finite.py merge --in=FILE,FILE,... [--maxd=1e-4 --kmin=6]         mode_tones_finite_high.csv and mode_tones_finite_high_fits.csv from the files of the runs of high (the rows whose first tone agrees with J - 8 to --maxd)
    mode_tones_finite.py ablate STATE... [--J= --M=]                            the full operator of mode_finite.py with its feedback terms switched on one at a time

Controls (--mutate=): c1 (c0 = 1), half (c0/2), sign (second-order term of the wrong sign, mode_tones.py's), ecoef (drops the e terms of the operator), e0 (e = 0),
shift (L = lam' + 1 - i omega), twin (the wrong sign of the lower coupling of the twin block), chain (dot 1 read at 1.5 instead of 1 in the chain of dots), arbe (e doubled in the arb route of high),
omega (omega x 1.1 in forms).
Numerical evidence. Float64 (eigenvalues of dense matrices); mode_tones.py needs python-flint. States are `M J a` / omega / digits text files of mode_finite.py."""
import csv
import math
import os
import sys
import time

import numpy as np
import scipy.linalg as sl

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "solver", "inner_conv"))
sys.path.insert(0, HERE)
import mode_finite as MF  # noqa: E402
import mode_tones as MT  # noqa: E402

KW, ARGS, MUT = MT.KW, MT.ARGS, MT.MUT
T0 = time.time()
SHIFT = 1 if MUT == "shift" else 2


def say(t):
    print(f"[{time.time() - T0:5.0f} s] {t}", flush=True)


def fold(x, w):
    return MT.fold(x, w)


class Bg:
    """the background of one state as float64 series: c harmonics, the scale s of the powers, e"""

    def __init__(self, path, J, D=None):
        st = MF.State(path, D=D)
        self.st, self.J, self.a, self.w, self.L = st, J, st.a, st.w, st.L
        self.e = 0.0 if MUT == "e0" else st.e
        self.s = round(0.85 * min(MF.rho_of(st, J), 1.0), 4)
        self.c = st.series(J)["c"]
        n = self.J + 1
        k = np.arange(n)
        self.DL = np.diag(k * 1.0) - np.diag((k[1:] - 1) * self.s, -1)
        self.DV = np.diag(-2.0 * k) + np.diag(k[1:] / self.s, 1) + np.diag((k[1:] - 1) * self.s, -1)

    @classmethod
    def from_c0(cls, c0, a, e, w, J, s=0.85):
        """a background that has only the mean c0 (a list of floats, the powers of v) of c, for the averaged equation of a state not stored"""
        b = cls.__new__(cls)
        b.st, b.J, b.a, b.w, b.L, b.e, b.s = None, J, a, w, 0, e, s
        b.c = np.array(c0[:J + 1], dtype=float)[:, None].astype(complex)
        k = np.arange(J + 1)
        b.DL = np.diag(k * 1.0) - np.diag((k[1:] - 1) * s, -1)
        b.DV = np.diag(-2.0 * k) + np.diag(k[1:] / s, 1) + np.diag((k[1:] - 1) * s, -1)
        return b

    def harmonic(self, h):
        """the series of the harmonic h of c, as a lower triangular Toeplitz matrix on the scaled powers"""
        n = self.J + 1
        f = self.c[:, self.L + h]
        if MUT == "c1" and h == 0:
            f = np.zeros(n, complex)
            f[0] = 1
        if MUT == "half" and h == 0:
            f = f / 2
        return sum(np.diag(np.full(n - d, f[d] * self.s ** d), -d) for d in range(n) if f[d] != 0) if np.any(f) else np.zeros((n, n), complex)

    def coupling(self, h):
        """[[0, C_h], [R 2 C_h DV / a, 0]], R = 1 + e (2 theta + 1)"""
        n = self.J + 1
        C = self.harmonic(h)
        R = np.eye(n) if MUT == "ecoef" else (1 + self.e) * np.eye(n) + 2 * self.e * self.DL
        Z = np.zeros((n, n), complex)
        return np.block([[Z, C], [2 * R @ C @ (self.DV / self.a), Z]])

    def diag(self):
        n = self.J + 1
        Z = np.zeros((n, n))
        return np.block([[-2 * self.DL, Z], [Z, -2 * self.DL - np.eye(n)]])

    def H0(self):
        return self.diag() + self.coupling(0)


def avg_tones(bg, tol=3e-3, step=8, raw=False):
    """eigenvalues lam' of the averaged equation that agree between J and J - step, Im >= 0 and Re > -1.5"""
    ev = sl.eigvals(bg.H0())
    sub = Bg.__new__(Bg)
    sub.__dict__.update(bg.__dict__)
    sub.J = bg.J - step
    sub.DL, sub.DV = bg.DL[:sub.J + 1, :sub.J + 1], bg.DV[:sub.J + 1, :sub.J + 1]
    sub.DL = np.diag(np.arange(sub.J + 1) * 1.0) - np.diag((np.arange(1, sub.J + 1) - 1) * bg.s, -1)
    sub.DV = np.diag(-2.0 * np.arange(sub.J + 1)) + np.diag(np.arange(1, sub.J + 1) / bg.s, 1) + np.diag((np.arange(1, sub.J + 1) - 1) * bg.s, -1)
    ev2 = sl.eigvals(sub.H0())
    good = [z for z in ev if np.isfinite(z) and z.imag >= -1e-9 and z.real > -1.5 and np.abs(ev2 - z).min() < tol]
    good = sorted(good, key=lambda z: z.imag)
    return (good, [z for z in ev2 if np.isfinite(z)]) if raw else good


def to_L(s, w):
    """the rate L = 2 + lam' - i omega, with Im L folded as the solved lists do"""
    L = SHIFT + s - 1j * w
    return complex(L.real, L.imag)


def first_pair_avg(tones, w):
    """the tone of the first pair: the lowest growth above the front tone (lam' = 0 is the front's twin, L = 2 - i omega)"""
    above = [z for z in tones if z.real > 1e-3 and z.imag > 0.5 * w]
    if not above:
        return None
    return min(above, key=lambda z: z.real)


def stack(bg, K, dmax=3):
    """eigenvalues L of the harmonic stack of the families mu = -(2K - 1) .. 2K - 1 (every coupling of c up to the harmonic 2 dmax): the test field on the background at all orders in the echoing part"""
    mus = list(range(-(2 * K - 1), 2 * K, 2))
    n = 2 * (bg.J + 1)
    Hc = {h: bg.coupling(h) for h in range(-2 * dmax, 2 * dmax + 1, 2)}
    D0 = bg.diag()
    H = np.zeros((len(mus) * n, len(mus) * n), complex)
    for i, m in enumerate(mus):
        for j, nu in enumerate(mus):
            h = m - nu
            if abs(h) <= 2 * dmax:
                H[i * n:(i + 1) * n, j * n:(j + 1) * n] = Hc[h] + ((D0 - 1j * m * bg.w * np.eye(n)) if i == j else 0)
    ev = sl.eigvals(H)
    return SHIFT + ev[np.isfinite(ev)]


def window(L, w, lo=1.0, hi=4.0):
    """the eigenvalues of the central families: |Im L| <= omega, with L and conj(L) kept"""
    return L[(L.real > lo) & (L.real < hi) & (np.abs(L.imag) <= w * 1.0001)]


def pair_of(L, w, front_below=None):
    """(mean, sq, kind, L1, L2) of the lowest tone above the front among eigenvalues L (the stack's, central window): a complex pair, or the two lowest real ones"""
    W = window(L, w)
    cx = sorted({(round(z.real, 7), round(abs(z.imag), 7)) for z in W if abs(z.imag) > 1e-5 and abs(z.imag) < w * 0.9999})
    re = sorted({round(z.real, 7) for z in W if abs(z.imag) <= 1e-5})
    return cx, re


def pt2(bg, s0, d=3):
    """second-order lam' of the tone near s0 (mode_tones.corrected_tone), the harmonics +-2d of c as the coupling"""
    n2 = 2 * (bg.J + 1)
    H = MT.acb_mat(n2, n2)
    A = bg.H0()
    for i in range(n2):
        for j in range(n2):
            if A[i, j] != 0:
                H[i, j] = MT.acb(float(A[i, j].real), float(A[i, j].imag))
    V = {}
    for dd in list(range(-d, 0)) + list(range(1, d + 1)):
        B = bg.coupling(2 * dd)
        m = MT.acb_mat(n2, n2)
        for i in range(n2):
            for j in range(n2):
                if B[i, j] != 0:
                    m[i, j] = MT.acb(float(B[i, j].real), float(B[i, j].imag))
        V[dd] = m
    z, dl = MT.corrected_tone(H, V, bg.w, MT.acb(s0.real, s0.imag), n2)
    return MT.cx(z + dl)


def tones_cmd():
    J, K = int(KW.get("J", 60)), int(KW.get("K", 6))
    for path in ARGS[1:]:
        bg = Bg(path, J, KW.get("D"))
        t = avg_tones(bg, float(KW.get("tol", 3e-3)))
        say(f"{os.path.basename(path)} D {bg.st.D} e {bg.e:.5g} omega {bg.w:.9f} J {J} s {bg.s}")
        for z in t:
            say(f"  lam' {z.real:10.6f} {z.imag:10.6f}   L {2 + z.real:9.6f} {z.imag - bg.w:+10.6f}")
        s1 = first_pair_avg(t, bg.w)
        if s1 is not None:
            c = pt2(bg, s1)
            say(f"  first pair: averaged L {2 + s1.real:.6f} {s1.imag - bg.w:+.6f}   second order L {2 + c.real:.6f} {c.imag - bg.w:+.6f}")
        L = stack(bg, K)
        cx, re = pair_of(L, bg.w)
        say(f"  stack K {K}: complex L (Re, |Im|) {cx[:4]}   real {re[:6]}")


TERMS = ("pz", "f1", "lop", "dw", "ze")


def pencil(st, J, M, s, scale=None, t=1.0):
    """the full operator of mode_finite.py at the explicit e terms of the operator scaled by t, each group also by scale[name]:
    pz  z's part of the variation of Q,        f1  the uE term of the E equation's source,   lop  the e1 terms of the E equation's left side,
    dw  the e terms of the y-row's own part,   ze  the e u Z Z-variation term of the y-row (through the variation of E)"""
    import copy
    import inspect
    import textwrap
    sc = dict.fromkeys(TERMS, 1.0)
    sc.update(scale or {})
    src = textwrap.dedent(inspect.getsource(MF.Pencil.__init__))
    rep = (("Pz = e * kr(UP, ne)", "Pz = SC['pz'] * e * kr(UP, ne)"),
           ("F1 = Ie + e1 * mm", "F1 = Ie + SC['f1'] * e1 * mm"),
           ("Lop = (1 + 2 * e1) * Ie + 2 * e1 * kr(DL, ne) - e1 * kr", "Lop = (1 + SC['lop'] * 2 * e1) * Ie + SC['lop'] * 2 * e1 * kr(DL, ne) - SC['lop'] * e1 * kr"),
           ("Io + e * (Io + 2 * kr(DL, no)) + e * mm(bg[\"uE\"], mo, mo)", "Io + SC['dw'] * (e * (Io + 2 * kr(DL, no)) + e * mm(bg[\"uE\"], mo, mo))"),
           ("+ e * kr(UP, no) @ mm(bg[\"Z\"], mo, me) @ Em", "+ SC['ze'] * e * kr(UP, no) @ mm(bg[\"Z\"], mo, me) @ Em"))
    for a, b in rep:
        assert src.count(a) == 1, a
        src = src.replace(a, b)
    s2 = copy.copy(st)
    s2.e = t * st.e
    s2.e1 = s2.e / (1 - s2.e)
    ns = dict(vars(MF), SC=sc)
    exec(src, ns)
    p = MF.Pencil.__new__(MF.Pencil)
    ns["__init__"](p, s2, J, M, s, None)
    return p


def window_eigs(ev, w, lo=0.5, hi=4.0):
    ev = ev[np.isfinite(ev)]
    return ev[(ev.real > lo) & (ev.real < hi) & (ev.imag >= -1e-6) & (ev.imag <= w * 1.0001)]


def ablate_cmd():
    J, M = int(KW.get("J", 30)), int(KW.get("M", 15))
    for path in ARGS[1:]:
        st = MF.State(path, D=KW.get("D"))
        s = round(0.85 * min(MF.rho_of(st, J), 1.0), 4)
        say(f"{os.path.basename(path)} D {st.D} omega {st.w:.9f} J {J} M {M} s {s}")
        cases = [("full, e terms x1", {}, 1.0), ("e terms x0", {}, 0.0)] + [(f"only {n} off", {n: 0.0}, 1.0) for n in TERMS] + [(f"only {n} on", {m: 0.0 for m in TERMS if m != n}, 1.0) for n in TERMS]
        for name, sc, t in cases:
            ev = sl.eigvals(-pencil(st, J, M, s, sc, t).A)
            sel = window_eigs(ev, st.w)
            sel = sel[np.argsort(sel.real)]
            say(f"  {name:20s} " + "  ".join(f"{z.real:.5f}{z.imag:+.5f}i" for z in sel[:8]))


def classify(L, w, ref=None):
    """(front, kind, L1, L2) of a stack spectrum: tones folded to |Im| <= omega / 2, the real one nearest 2 is the front, the first pair is the complex tone nearest ref (the pair at the
    next higher D; with no ref the one of lowest Re above 1.5), else the two real tones nearest ref"""
    L = L[np.isfinite(L)]
    L = L[np.abs(L.imag) <= w * 1.0001]
    im = ((L.imag + w / 2) % w) - w / 2
    t = sorted({(round(a, 5), round(abs(b), 5)) for a, b in zip(L.real, im) if 1.5 < a < 3.6})
    real = [a for a, b in t if b < 2e-3]
    cx = [(a, b) for a, b in t if b >= 2e-3]
    front = min(real, key=lambda a: abs(a - 2)) if real and min(abs(a - 2) for a in real) < 0.05 else float("nan")
    rest = [a for a in real if abs(a - front) > 5e-3] if front == front else real
    r0 = ref if ref is not None else None
    if cx and (r0 is None or min(abs(complex(*c) - r0) for c in cx) < 0.5):
        a, b = min(cx) if r0 is None else min(cx, key=lambda c: abs(complex(*c) - r0))
        return front, "pair", complex(a, b), complex(a, -b)
    if len(rest) >= 2:
        rest = sorted(rest) if r0 is None else sorted(sorted(rest, key=lambda a: abs(a - r0.real))[:2])
        return front, "real", complex(rest[0]), complex(rest[1])
    return front, "none", complex("nan"), complex("nan")


def mean_sq(kind, L1, L2):
    if kind == "none":
        return float("nan"), float("nan")
    return ((L1.real + L2.real) / 2, (L1.imag ** 2 if kind == "pair" else -(((L1 - L2) / 2).real ** 2)))


def cone_x():
    """{(solution, D text): x} of cone_law_J.csv, and for every other finite D the x of J(1/n) interpolated by a cubic spline through the table's rows and its D = infinity row"""
    from scipy.interpolate import CubicSpline
    rows = {}
    for r in csv.DictReader(open(os.path.join(HERE, "cone_law_J.csv"))):
        rows.setdefault(r["solution"], []).append((r["D"], float(r["J"]), float(r["x"])))
    out = {}
    for k, v in rows.items():
        for d, J, x in v:
            out[(k, d)] = (x, "table")
        pts = sorted({(0.0 if d == "inf" else 1 / (float(d) - 2), J) for d, J, x in v})
        if len(pts) > 3:
            out[(k, "spline")] = CubicSpline([p[0] for p in pts], [p[1] for p in pts])
    return out


def x_of(tab, sol, dtxt):
    """(x, how) of a state: the table's, or from the spline of J(1/n) (inside the table's range of 1/n only)"""
    if (sol, dtxt) in tab:
        return tab[(sol, dtxt)]
    sp = tab.get((sol, "spline"))
    if sp is None or not (sp.x[0] <= 1 / (float(dtxt) - 2) <= sp.x[-1]):
        return float("nan"), ""
    n = float(dtxt) - 2
    J = float(sp(1 / n))
    return J / (J + n / 2), "spline"


FCOLS = ["solution", "D", "e", "omega", "x", "avg_Re", "avg_Im", "pt2_Re", "pt2_Im", "stack_front", "stack_kind", "L1_Re", "L1_Im", "L2_Re", "L2_Im", "stack_mean", "stack_sq", "dmean_J12", "dsq_J12", "J", "K"]


def first_dot(sol, w):
    """the references of the first dot at D = infinity from mode_tones_table.csv: the averaged tone, and the corrected one as the stack's pair"""
    r = next(r for r in csv.DictReader(open(os.path.join(HERE, "mode_tones_table.csv"))) if r["solution"] == str(sol) and r["dot"] == "1")
    s1 = complex(float(r["growth_averaged"]) - 2, float(r["freq_averaged"]))
    im = abs(((float(r["freq_corrected"]) - w + w / 2) % w) - w / 2)
    return s1, complex(float(r["growth_corrected"]), im)


def forecast_row(path, J, K, D=None, ref=(None, None)):
    """one row and the references (the averaged tone, the stack's pair) the next lower D follows"""
    name = os.path.basename(path)
    bg = Bg(path, J, "inf" if name[0] == "n" else D)
    sol, dtxt = name.split("_")[0][1:] if name[0] == "s" else name[1:-4], name.split("_")[1][1:] if name[0] == "s" else "inf"
    t = avg_tones(bg)
    cand = [z for z in t if -0.5 < z.real < 1.5 and z.imag > 0.3 * bg.w and z.real > 0.05]
    if ref[0] is None and dtxt == "inf":
        ref = first_dot(sol, bg.w)
    if cand and ref[0] is not None:
        s1 = min(cand, key=lambda z: abs(z - ref[0]))
    else:
        c2 = [z for z in cand if z.real > 0.1]
        s1 = min(c2, key=lambda z: z.imag) if c2 else None
    nan = complex("nan")
    a = complex(SHIFT + s1.real, s1.imag - bg.w) if s1 is not None else nan
    p = pt2(bg, s1) if s1 is not None else nan
    p = complex(SHIFT + p.real, p.imag - bg.w) if s1 is not None else nan
    front, kind, L1, L2 = classify(stack(bg, K), bg.w, ref[1])
    mean, sq = mean_sq(kind, L1, L2)
    bg2 = Bg(path, J - 12, "inf" if name[0] == "n" else D)
    _, kind2, M1, M2 = classify(stack(bg2, K), bg.w, ref[1])
    mean2, sq2 = mean_sq(kind2, M1, M2)
    dmean, dsq = abs(mean - mean2), abs(sq - sq2)
    row = dict(solution=sol, D=dtxt, e=bg.e, omega=bg.w, x="", avg_Re=a.real, avg_Im=a.imag, pt2_Re=p.real, pt2_Im=p.imag, stack_front=front, stack_kind=kind,
               L1_Re=L1.real, L1_Im=L1.imag, L2_Re=L2.real, L2_Im=L2.imag, stack_mean=mean, stack_sq=sq, dmean_J12=dmean, dsq_J12=dsq, J=J, K=K)
    return row, (s1, complex(mean, abs(L1.imag)) if kind != "none" else ref[1])


def _job(a):
    """the states of one solution from D = infinity down: each follows the pair of the one before"""
    J, K, paths = a[0], a[1], a[2]
    ref, rows = (None, None), []
    for q in paths:
        row, ref = forecast_row(q, J, K, None, ref)
        rows.append(row)
    return rows


def state_paths(d, sols):
    """{solution: [D = infinity state, then the finite D states from high to low D]}"""
    inf = os.path.join(os.path.dirname(d), "states_inf")
    out = {}
    for k in sols:
        fs = [os.path.join(d, f) for f in os.listdir(d) if f.startswith(f"s{k}_D") and f.endswith(".txt")]
        fs.sort(key=lambda q: -float(os.path.basename(q).split("_")[1][1:]))
        out[k] = [os.path.join(inf, f"n{k}.txt")] + fs
    return out


def forecast_cmd():
    import concurrent.futures as cf
    import multiprocessing as mp
    d = os.path.expanduser(KW.get("states", "~/Source/out-fintones/states"))
    sols = KW.get("solutions", "23456").replace(",", "")
    J, K = int(KW.get("J", 60)), int(KW.get("K", 6))
    paths = state_paths(d, sols)
    say(f"{sum(map(len, paths.values()))} states, J {J}, K {K}, procs {KW.get('procs', 3)}")
    with cf.ProcessPoolExecutor(int(KW.get("procs", 3)), mp_context=mp.get_context("spawn")) as ex:
        rows = [r for part in ex.map(_job, [(J, K, q) for q in paths.values()]) for r in part]
    out = KW.get("out", os.path.join(HERE, "mode_tones_finite_forecast.csv"))
    old = [r for r in csv.DictReader(open(out)) if r["solution"] not in set(sols)] if KW.get("keep") and os.path.exists(out) else []
    with open(out, "w", newline="") as h:
        wr = csv.DictWriter(h, FCOLS)
        wr.writeheader()
        for r in old:
            wr.writerow(r)
        for r in rows:
            wr.writerow({k: (f"{v:.9f}" if isinstance(v, float) else v) for k, v in r.items()})
    for r in rows:
        say(f"s{r['solution']} D {r["D"]:>9} {r['stack_kind']:5s} front {r['stack_front']:.5f} mean {r['stack_mean']:.5f} sq {r['stack_sq']:+.5f}   avg {r['avg_Re']:.5f}{r['avg_Im']:+.5f}i")
    say(f"wrote {out}")


def solved_rows():
    """{(solution, D text): dict(front, kind, mean, sq)} from chain_finite_pairs.csv (block of the nearest known modes) and, where it has no row, chain_finite_rates.csv"""
    out = {}
    best = {}
    for r in csv.DictReader(open(os.path.join(HERE, "chain_finite_pairs.csv"))):
        key = r["solution"], r["D"]
        if key not in best or float(r["known_modes_off_by"]) < float(best[key]["known_modes_off_by"]):
            best[key] = r
    for k, r in best.items():
        out[k] = dict(front=float(r["front_Re"]), kind=r["kind"], mean=float(r["mean_Re"]), sq=float(r["sq"]), src="chain_finite_pairs.csv")
    rates = {}
    for r in csv.DictReader(open(os.path.join(HERE, "chain_finite_rates.csv"))):
        if r["D"] != "inf":
            rates.setdefault((r["solution"], r["D"]), {})[int(r["m"])] = r
    for k, m in rates.items():
        if k not in out and 0 in m and 1 in m:
            re, im = float(m[1]["Re"]), float(m[1]["Im"])
            out[k] = dict(front=float(m[0]["Re"]), kind="pair", mean=re, sq=im * im, src="chain_finite_rates.csv")
    return out


SCOLS = ["solution", "D", "x", "x_from", "kind_solved", "front_solved", "mean_solved", "sq_solved", "front_avg", "mean_avg", "sq_avg", "miss_mean_avg", "miss_sq_avg", "mean_pt2", "sq_pt2", "miss_mean_pt2", "miss_sq_pt2",
         "kind_stack", "front_stack", "mean_stack", "sq_stack", "miss_front_stack", "miss_mean_stack", "miss_sq_stack", "source"]


def score_cmd():
    sv = solved_rows()
    tab = cone_x()
    rows = []
    for r in csv.DictReader(open(KW.get("forecast", os.path.join(HERE, "mode_tones_finite_forecast.csv")))):
        key = (r["solution"], r["D"])
        if key not in sv:
            continue
        s = sv[key]
        am, asq = float(r["avg_Re"]), float(r["avg_Im"]) ** 2
        pm, psq = float(r["pt2_Re"]), float(r["pt2_Im"]) ** 2
        tm, tsq, tf = float(r["stack_mean"]), float(r["stack_sq"]), float(r["stack_front"])
        x, how = x_of(tab, r["solution"], r["D"])
        rows.append(dict(solution=r["solution"], D=r["D"], x=x, x_from=how, kind_solved=s["kind"], front_solved=s["front"], mean_solved=s["mean"], sq_solved=s["sq"], front_avg=2.0 if MUT != "shift" else 1.0,
                         mean_avg=am, sq_avg=asq, miss_mean_avg=am - s["mean"], miss_sq_avg=asq - s["sq"], mean_pt2=pm, sq_pt2=psq, miss_mean_pt2=pm - s["mean"], miss_sq_pt2=psq - s["sq"],
                         kind_stack=r["stack_kind"], front_stack=tf, mean_stack=tm, sq_stack=tsq, miss_front_stack=tf - s["front"], miss_mean_stack=tm - s["mean"], miss_sq_stack=tsq - s["sq"], source=s["src"]))
    out = KW.get("out", os.path.join(HERE, "mode_tones_finite_table.csv"))
    with open(out, "w", newline="") as h:
        wr = csv.DictWriter(h, SCOLS)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.6f}" if isinstance(v, float) else v) for k, v in r.items()})
    say(f"{len(rows)} rows scored; wrote {out}")
    for r in rows:
        say(f"s{r['solution']} D {r['D']:>8} solved {r['kind_solved']:4s} front {r['front_solved']:.4f} mean {r['mean_solved']:.4f} sq {r['sq_solved']:+.4f} | stack {r['kind_stack']:4s} front {r['front_stack']:.4f} mean {r['mean_stack']:.4f} sq {r['sq_stack']:+.4f} | avg sq {r['sq_avg']:+.4f} pt2 sq {r['sq_pt2']:+.4f}")
    meet = {}
    for r in rows:
        meet.setdefault(r["solution"], []).append(r)
    import chain_finite as CF
    for k, rs in sorted(meet.items()):
        for name in ("stack", "pt2", "avg"):
            ds = [float(r["D"]) for r in rs]
            sq = [float(r["sq_" + name]) for r in rs]
            ok = [i for i in range(len(ds)) if math.isfinite(sq[i])]
            ds, sq = [ds[i] for i in ok], [sq[i] for i in ok]
            if len(ds) < 3 or min(sq) > 0 or max(sq) < 0:
                say(f"solution {k} {name}: sq of the first pair does not change sign over D {min(ds):g} to {max(ds):g} ({len(ds)} rows), smallest sq {min(sq):+.4f}")
                continue
            f = CF.meeting_roots(ds, sq)
            Dm = [q[3] for q in f]
            say(f"solution {k} {name}: meeting at D {min(Dm):.3f} to {max(Dm):.3f} ({len(f)} fits)")


def blocks_e(c0, a, J, e):
    """mode_tones.blocks with the rows of the lower coupling times R = (1 + e) + 2 e DL (unscaled powers): row i becomes (1 + e + 2 e i) row i - 2 e (i - 1) row i - 1"""
    n = J + 1
    H = MT.blocks(c0, a, J)
    if MUT == "ecoef":
        return H
    low = [[H[n + i, j] for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            v = (1 + e + 2 * e * i) * low[i][j]
            if i:
                v = v - 2 * e * (i - 1) * low[i - 1][j]
            H[n + i, j] = v
    return H


def tones_arb(c0, a, J, e, tol, step=8, raw=False):
    ev = lambda JJ: [MT.cx(z) for z in blocks_e(c0[:JJ + 1], a, JJ, e).eig(algorithm="approx")]
    e1, e2 = ev(J), ev(J - step)
    good = sorted([z for z in e1 if min(abs(z - y) for y in e2) < tol and z.imag >= -1e-12 and z.real > -1.5], key=lambda z: z.imag)
    return (good, e2) if raw else good


def c0_curve_arb(th0, beta, a, J, N=1024, r=0.9):
    """c0_curve with the sum done in arb at mode_tones.py's precision (aliasing 0.9^(N - J), N 1024, J <= 300)"""
    arb, acb = MT.arb, MT.acb
    pi = arb.pi()

    def G(t):
        m = acb(-2 * t).exp()
        kk = m.elliptic_k()
        return 4 / (pi * pi) * (1 - m) * kk * kk

    g0 = G(th0).real
    r = arb(r)
    f = []
    for mm in range(N):
        v = r * acb(0, 2 * pi * mm / N).exp()
        f.append((G(th0 + beta * a * v / (1 - v)) / g0).sqrt())
    out = []
    for j in range(J + 1):
        tot = acb(0)
        for mm in range(N):
            tot += f[mm] * acb(0, -2 * pi * ((j * mm) % N) / N).exp()
        out.append((tot / (N * r ** j)).real)
    return out, g0


def c0_curve(th0, beta, a, J, N=None, r=None):
    """the powers of v of c0 = sqrt(G(th0 + beta u) / G(th0)), u = a v / (1 - v), as mode_tones.leading builds them"""
    arb, acb = MT.arb, MT.acb
    pi = arb.pi()

    def G(t):
        m = acb(-2 * t).exp()
        kk = m.elliptic_k()
        return 4 / (pi * pi) * (1 - m) * kk * kk

    g0 = G(th0).real
    N = N or max(512, 1 << (4 * J - 1).bit_length())
    r = r or (0.9 if J <= 100 else math.exp(-8.0 / J))
    f = np.empty(N, complex)
    for mm in range(N):
        v = arb(r) * acb(0, 2 * pi * mm / N).exp()
        z = (G(th0 + beta * a * v / (1 - v)) / g0).sqrt()
        f[mm] = complex(float(z.real), float(z.imag))
    out = np.fft.fft(f)[: J + 1].real / (N * r ** np.arange(J + 1))
    return [float(x) for x in out], g0


def curve_point(rho):
    """(F, theta0) of the limit curve at k/n = rho: cubic splines of ln F and ln theta0 against ln rho through data/limit_curve.csv"""
    from scipy.interpolate import CubicSpline
    rows = sorted((float(r["k_over_n"]), float(r["F"]), float(r["theta0"])) for r in csv.DictReader(open(os.path.join(ROOT, "solver", "inner_conv", "data", "limit_curve.csv"))))
    x = np.log([r[0] for r in rows])
    return math.exp(CubicSpline(x, np.log([r[1] for r in rows]))(math.log(rho))), math.exp(CubicSpline(x, np.log([r[2] for r in rows]))(math.log(rho)))


def high_point(k, rho, J, frac, ref=None, tol=3e-3):
    """the first dot of the averaged equation of a high solution k at k/n = rho: n = k / rho, omega = 2 pi sqrt(n) / F, c0 of the limit curve, e = 1/n.
    The first dot is the lowest tone of growth above 2.05, or with a ref the tone nearest to it"""
    arb = MT.arb
    n = k / rho
    F, th0 = curve_point(rho)
    w = 2 * math.pi * math.sqrt(n) / F
    g0 = c0_curve(arb(th0), arb(0), arb(1), 0)[1]
    beta = w * w * float(g0) / 2
    a = frac * 2 * th0 / beta
    if KW.get("arb"):
        c0, _ = c0_curve_arb(arb(th0), arb(beta), arb(a), J)
        if MUT == "c1":
            c0 = [arb(1)] + [arb(0)] * J
        e = arb(0) if MUT == "e0" else arb(2 if MUT == "arbe" else 1) / n
        ts, r2 = tones_arb(c0, arb(a), J, e, tol, raw=True)
        cand = [complex(z.real, z.imag) for z in ts if z.real > 0.05 and z.imag > 1e-6]
        raw2 = [z for z in r2 if z.real > 0.05 and z.imag > 1e-6]
    else:
        c0, _ = c0_curve(arb(th0), arb(beta), arb(a), J)
        if MUT == "c1":
            c0 = [1.0] + [0.0] * J
        bg = Bg.from_c0(c0, a, 0.0 if MUT == "e0" else 1 / n, w, J)
        ts, r2 = avg_tones(bg, tol, raw=True)
        cand = [z for z in ts if z.real > 0.05 and z.imag > 1e-6]
        raw2 = [z for z in r2 if z.real > 0.05 and z.imag > 1e-6]
    if not cand:
        return None
    s1 = min(cand, key=lambda z: z.real) if ref is None else min(cand, key=lambda z: abs(z - ref))
    im = ((s1.imag + w / 2) % w) - w / 2
    low2 = min((z for z in raw2 if abs(z - s1) < 1.0), key=lambda z: abs(z - s1), default=None)
    dj = abs(low2 - s1) if low2 is not None else float("inf")
    return dict(k=k, rho=rho, n=n, omega=w, mean=SHIFT + s1.real, im=im, sq=im * im, s1=s1, ntones=len(cand), dJ8=dj)


HCOLS = ["x", "k_over_n", "k", "D", "omega", "front", "mean", "Im_L", "sq", "J", "frac", "dJ8"]
FITCOLS = ["x", "quantity", "model", "limit", "slope", "rms", "ks"]


def high_fits(rows):
    """per x and quantity, the fit q = q_inf + b g(k) over the k's, g = 1/k or 1/omega^2, by la.polyfit; rms is the fit's residual rms, not an error bar of q_inf"""
    sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
    import la
    out = []
    for x in sorted({r["x"] for r in rows}):
        pts = [r for r in rows if r["x"] == x]
        if len(pts) < 3:
            continue
        for q in ("mean", "sq"):
            y = np.array([r[q] for r in pts])
            for model, g in (("1/k", [1 / r["k"] for r in pts]), ("1/omega^2", [1 / r["omega"] ** 2 for r in pts])):
                g = np.array(g)
                b, c = la.polyfit(g, y, 1)
                out.append(dict(x=x, quantity=q, model=model, limit=c, slope=b, rms=float(np.sqrt(np.mean((y - (b * g + c)) ** 2))), ks=len(pts)))
    return out


def merge_cmd():
    """the rows of the --in= CSVs of high (comma list) with dJ8 below --maxd (1e-4), each (x, k) once, to --out, and per x and quantity the fits q = q_inf + b g over k >= --kmin
    (g = 1/k, 1/omega^2, and 1/k with 1/k^2) by la.polyfit; rms is the fit's residual rms, not an error bar of the limit"""
    sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
    import la
    maxd = float(KW.get("maxd", 1e-4))
    rows = {}
    for p in KW["in"].split(","):
        for r in csv.DictReader(open(os.path.expanduser(p))):
            r = {q: (float(v) if q not in ("k", "J") else int(float(v))) for q, v in r.items()}
            if r["dJ8"] < maxd:
                rows[(r["x"], r["k"])] = r
    rows = [rows[q] for q in sorted(rows)]
    out = KW.get("out", os.path.join(HERE, "mode_tones_finite_high.csv"))
    with open(out, "w", newline="") as h:
        wr = csv.DictWriter(h, HCOLS)
        wr.writeheader()
        for r in rows:
            wr.writerow({q: (f"{v:.9f}" if isinstance(v, float) else v) for q, v in r.items()})
    say(f"wrote {out}: {len(rows)} rows with dJ8 below {maxd:g}")
    kmin = int(KW.get("kmin", 6))
    fits = []
    for x in sorted({r["x"] for r in rows}):
        pts = [r for r in rows if r["x"] == x and r["k"] >= kmin]
        if len(pts) < 4:
            continue
        for q in ("mean", "sq", "Im_L"):
            y = np.array([r[q] for r in pts])
            for model, g, deg in (("1/k", [1 / r["k"] for r in pts], 1), ("1/omega^2", [1 / r["omega"] ** 2 for r in pts], 1), ("1/k + 1/k^2", [1 / r["k"] for r in pts], 2)):
                co = la.polyfit(np.array(g), y, deg)
                res = y - np.polyval(co, np.array(g))
                fits.append(dict(x=x, quantity=q, model=model, limit=co[-1], slope=co[-2], rms=float(np.sqrt(np.mean(res ** 2))), ks=len(pts)))
                say(f"x {x:.2f} {q:5s} {model:12s} limit {co[-1]:.5f} slope {co[-2]:+.4f} rms {fits[-1]['rms']:.1e}  k {pts[0]['k']}-{pts[-1]['k']} ({len(pts)})")
    fo = KW.get("fits", out.replace(".csv", "_fits.csv"))
    with open(fo, "w", newline="") as h:
        wr = csv.DictWriter(h, FITCOLS)
        wr.writeheader()
        for r in fits:
            wr.writerow({q: (f"{v:.9f}" if isinstance(v, float) else v) for q, v in r.items()})
    say(f"wrote {fo}")


def high_cmd():
    frac = float(KW.get("frac", 0.65))
    jk = float(KW.get("Jk", 14))
    xs = [float(v) for v in KW.get("xs", "0.1,0.2,0.3,0.35,0.4").split(",")]
    ks = [int(v) for v in KW.get("ks", "10,20,50,100").split(",")]
    x0 = float(KW.get("x0", 0.001))
    rows = []
    for k in ks:
        ref = None
        for x in ([x0] if x0 > 0 else []) + xs:
            J = int(jk * (1 + x) * k + 20) if "J" not in KW else int(KW["J"])
            rho = x / (4 * (1 - x))
            p = high_point(k, rho, J, frac, ref)
            if p is None:
                say(f"k {k} x {x}: no tone")
                continue
            ref = p["s1"]
            say(f"k {k:3d} x {x:.3f} n {p['n']:8.2f} omega {p['omega']:7.3f}  mean {p['mean']:.6f}  Im L {p['im']:+.6f}  sq {p['sq']:+.6f}  J {J}  dJ8 {p['dJ8']:.1e}")
            if x in xs:
                rows.append(dict(x=x, k_over_n=rho, k=k, D=p["n"] + 2, omega=p["omega"], front=2.0, mean=p["mean"], Im_L=p["im"], sq=p["sq"], J=J, frac=frac, dJ8=p["dJ8"]))
    out = KW.get("out", os.path.join(HERE, "mode_tones_finite_high.csv"))
    with open(out, "w", newline="") as h:
        wr = csv.DictWriter(h, HCOLS)
        wr.writeheader()
        for r in rows:
            wr.writerow({q: (f"{v:.9f}" if isinstance(v, float) else v) for q, v in r.items()})
    say(f"wrote {out}")
    fits = high_fits(rows)
    fo = KW.get("fits", out.replace(".csv", "_fits.csv"))
    with open(fo, "w", newline="") as h:
        wr = csv.DictWriter(h, FITCOLS)
        wr.writeheader()
        for r in fits:
            wr.writerow({q: (f"{v:.9f}" if isinstance(v, float) else v) for q, v in r.items()})
            say(f"x {r['x']:.2f} {r['quantity']:4s} {r['model']:10s} limit {r['limit']:.5f} slope {r['slope']:+.4f} rms {r['rms']:.2e}")
    say(f"wrote {fo}")


FOCOLS = ["quantity", "form", "limit", "slope", "miss_9", "miss_10"]


def forms_fit(d):
    sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
    import la
    T = {}
    for r in csv.DictReader(open(os.path.join(HERE, "mode_tones_table.csv"))):
        if r["dot"] == "1":
            T[int(r["solution"])] = r
    om = {k: float(open(os.path.join(d, f"n{k}.txt")).read().split("\n")[1]) * (1.1 if MUT == "omega" else 1) for k in range(4, 11)}
    out = []
    for col in ("growth_solved", "growth_averaged", "growth_corrected"):
        y = {k: float(T[k][col]) for k in om}
        for form, g in (("1/k", lambda k: 1 / k), ("1/omega^2", lambda k: 1 / om[k] ** 2)):
            tr = [k for k in om if k <= 8]
            b, c = la.polyfit(np.array([g(k) for k in tr]), np.array([y[k] for k in tr]), 1)
            miss = {k: c + b * g(k) - y[k] for k in (9, 10)}
            out.append(dict(quantity=col, form=form, limit=c, slope=b, miss_9=miss[9], miss_10=miss[10]))
    return out


def forms_cmd():
    """at D = infinity, the growth of dot 1 of solutions 4-8 (solved, averaged, corrected; mode_tones_table.csv) fitted by q = q_inf + b g, g = 1/k or 1/omega^2 (omega of
    the states of --states), by la.polyfit; miss_k is the fit minus the table at the solutions 9 and 10 that the fit did not use (a miss, not an error bar)"""
    out = forms_fit(os.path.expanduser(KW.get("states", "~/Source/out-fintones/states_inf")))
    for r in out:
        say(f"{r['quantity']:16s} {r['form']:10s} limit {r['limit']:.4f} slope {r['slope']:+.4f} miss at 9 {r['miss_9']:+.4f}, at 10 {r['miss_10']:+.4f}")
    fo = KW.get("out", os.path.join(HERE, "mode_tones_finite_forms.csv"))
    with open(fo, "w", newline="") as h:
        wr = csv.DictWriter(h, FOCOLS)
        wr.writeheader()
        for r in out:
            wr.writerow({q: (f"{v:.6g}" if isinstance(v, float) else v) for q, v in r.items()})
    say(f"wrote {fo}")


SLCOLS = ["solution", "e1", "e2", "front_solved", "sq_solved", "sq_stack", "mean_solved", "mean_stack", "mean_avg"]


def slopes_cmd():
    """per solution, the difference quotient dX/de between its two largest-D rows of mode_tones_finite_table.csv, for the solved quantities and the stack's"""
    rows = {}
    for r in csv.DictReader(open(KW.get("table", os.path.join(HERE, "mode_tones_finite_table.csv")))):
        rows.setdefault(r["solution"], []).append(r)
    out = []
    for k, v in rows.items():
        a, b = v[0], v[1]
        e1, e2 = 1 / (float(a["D"]) - 2), 1 / (float(b["D"]) - 2)
        d = {c: (float(b[c]) - float(a[c])) / (e2 - e1) for c in SLCOLS[3:]}
        out.append(dict(solution=k, e1=e1, e2=e2, **{c: d[c] for c in SLCOLS[3:]}))
        say(f"solution {k}: " + "  ".join(f"d{c}/de {d[c]:+.2f}" for c in SLCOLS[3:]))
    fo = KW.get("out", os.path.join(HERE, "mode_tones_finite_slopes.csv"))
    with open(fo, "w", newline="") as h:
        wr = csv.DictWriter(h, SLCOLS)
        wr.writeheader()
        for r in out:
            wr.writerow({q: (f"{v:.6g}" if isinstance(v, float) else v) for q, v in r.items()})
    say(f"wrote {fo}")


def check_cmd():
    """every check prints PASS or FAIL and the exit code is 1 if any fails; --mutate= breaks one input: c1, half (the mean c), sign (second order), ecoef (the e terms of the
    lower rows), e0 (e set to 0), shift (L = lam' + 1 for lam' + 2), twin, chain, arbe (e doubled in the arb route of high), omega (omega x 1.1 in forms)"""
    d = os.path.expanduser(KW.get("states", "~/Source/out-fintones/states"))
    fin = os.path.join(d, "s2_D35.4278_M33_J200_a0.08.txt")
    tab = {(r["solution"], r["dot"]): r for r in csv.DictReader(open(os.path.join(HERE, "mode_tones_table.csv")))}
    bad = []

    def verdict(name, ok, detail):
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")
        if not ok:
            bad.append(name)

    for k in (2, 3):
        t = tab[(str(k), "1")]
        bg = Bg(os.path.join(d.replace("states", "states_inf"), f"n{k}.txt"), 60, "inf")
        s1 = first_pair_avg(avg_tones(bg), bg.w)
        g, f = float(t["growth_averaged"]), float(t["freq_averaged"])
        if s1 is None:
            verdict(f"e = 0 first order, solution {k}", False, "no first tone")
            continue
        miss = max(abs(2 + s1.real - g), abs(s1.imag - f))
        verdict(f"e = 0 first order, solution {k}", miss < 5e-6, f"averaged tone {2 + s1.real:.6f} {s1.imag:.6f} against the table {g:.6f} {f:.6f}, miss {miss:.1e} (bound 5e-6)")
        p = pt2(bg, s1)
        g, f = float(t["growth_corrected"]), float(t["freq_corrected"])
        miss = max(abs(2 + p.real - g), abs(p.imag - f))
        verdict(f"e = 0 second order, solution {k}", miss < 2e-4, f"corrected tone {2 + p.real:.6f} {p.imag:.6f} against the table {g:.6f} {f:.6f}, miss {miss:.1e} (bound 2e-4)")
    bg1 = Bg(os.path.join(d.replace("states", "states_inf"), "n2.txt"), 80, "inf")
    bg0 = Bg(os.path.join(d.replace("states", "states_inf"), "n2.txt"), 60, "inf")
    a1, a0 = first_pair_avg(avg_tones(bg1), bg1.w), first_pair_avg(avg_tones(bg0), bg0.w)
    dj = abs(a1 - a0) if a1 is not None and a0 is not None else float("inf")
    verdict("J 60 and J 80, solution 2", dj < 1e-6, f"first tones differ by {dj:.1e} (bound 1e-6)")
    bg = Bg(fin, 40, None)
    fr, kind, L1, L2 = classify(stack(bg, 6), bg.w, None)
    verdict("front L = 2 at finite e, solution 2 D 35.4278", abs(fr - 2) < 3e-3, f"the stack's real tone is {fr:.5f} (K 6, J 40; bound 3e-3 of truncation)")
    e_on = mean_sq(*classify(stack(bg, 6), bg.w, None)[1:])
    bg.e = 0.0
    e_off = mean_sq(*classify(stack(bg, 6), bg.w, None)[1:])
    verdict("e changes the pair, solution 2 D 35.4278", abs(e_on[1] - e_off[1]) > 0.05, f"sq {e_on[1]:+.4f} with e, {e_off[1]:+.4f} with e = 0 (bound 0.05)")
    pf = high_point(6, 0.1 / (4 * 0.9), 80, 0.65, None)
    KW["arb"] = "1"
    pa = high_point(6, 0.1 / (4 * 0.9), 80, 0.65, None)
    del KW["arb"]
    miss = abs(pf["s1"] - pa["s1"]) if pf and pa else float("inf")
    verdict("float64 and arb eigenvalues of the first tone, k 6, x 0.1, J 80", miss < 1e-7, f"{pf['s1']:.8f} and {pa['s1']:.8f}, miss {miss:.1e} (bound 1e-7)" if pf and pa else "no tone")
    st = [r for r in csv.DictReader(open(os.path.join(HERE, "mode_tones_finite_high.csv"))) if r["k"] == "6" and r["x"].startswith("0.1000")][0]
    ph = high_point(6, 0.1 / (4 * 0.9), int(st["J"]), float(st["frac"]), None)
    miss = max(abs(ph["mean"] - float(st["mean"])), abs(ph["im"] - float(st["Im_L"]))) if ph else float("inf")
    verdict("high reproduces its stored row, k 6, x 0.1", miss < 1e-6, f"mean {ph['mean']:.8f} and Im L {ph['im']:.8f} against {st['mean']} and {st['Im_L']}, miss {miss:.1e} (bound 1e-6)" if ph else "no tone")
    fo = forms_fit(os.path.expanduser("~/Source/out-fintones/states_inf"))
    q = [r for r in fo if r["quantity"] == "growth_solved" and r["form"] == "1/omega^2"][0]
    verdict("growth of dot 1 against 1/omega^2, solutions 4-8", abs(q["limit"] - 1.9398) < 5e-4 and abs(q["slope"] - 4.672) < 5e-3, f"limit {q['limit']:.4f} slope {q['slope']:.4f} (the quoted 1.9398 and 4.672, bound 5e-4, 5e-3)")
    rng = np.random.default_rng(7)
    n, w = 7, 2.3
    S = rng.normal(size=(n, n)) + 3 * np.eye(n)
    lam = np.array([0.6 + 3.7j, 0.6 - 3.7j, 1.1 + 5.9j, 1.1 - 5.9j, 0.9 + 8.1j, 0.9 - 8.1j, 0.0 + 0j])
    Si = np.linalg.inv(S)
    H = S @ np.diag(lam) @ Si
    E = lambda a, b, v: S @ (v * np.outer(np.eye(n)[a], np.eye(n)[b])) @ Si
    Cp, Cm = E(0, 1, 0.31 + 0.1j), E(1, 0, 0.27 - 0.1j)
    ex = np.linalg.eigvals(np.block([[H - 1j * w * np.eye(n), Cp], [Cm, H + 1j * w * np.eye(n)]]))
    P, La, Lb = twin_block(sl.eig(H, left=True, right=True), lam[0], w, Cp, Cm)
    miss = max(min(abs(ex + SHIFT - q)) for q in (La, Lb))
    verdict("planted twin block", miss < 1e-9 and abs(P - (0.31 + 0.1j) * (0.27 - 0.1j)) < 1e-12, f"the two block eigenvalues are {miss:.1e} from the exact stack's (bound 1e-9), P {P:.6f}")
    ms = np.arange(2, 6, dtype=float)
    sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
    h = chain_h({int(m): 0.7 + 1.1 * m - 0.03 * m * m + 0.002 * m ** 3 for m in ms})
    verdict("planted chain of dots", abs(h - (0.7 + 1.1 - 0.03 + 0.002)) < 1e-9, f"dot 1 from the cubic through dots 2 to 5: {h:.9f} against {0.7 + 1.1 - 0.03 + 0.002:.9f} (bound 1e-9)")
    if bad:
        say("FAILED: " + ", ".join(bad))
        sys.exit(1)
    say("all checks passed")


TCOLS = ["solution", "D", "omega", "J", "gap_ref", "sq_avg", "P_Re", "P_Im", "sq_blk", "h0", "P0", "hb", "Pb", "sq_pt2", "sq_full", "n_dots", "h_chain", "sq_solved", "P_solved"]


def chain_h(dots):
    """Im of dot 1 from the polynomial in the dot number through the dots 2 and up (degree at most 3): {m: Im}"""
    ms = sorted(m for m in dots if m >= 2)
    if len(ms) < 2:
        return None
    deg = min(len(ms) - 1, 3)
    import la
    c = la.polyfit(np.array(ms[:deg + 1], float), np.array([dots[m] for m in ms[:deg + 1]]), deg)
    return float(np.polyval(c, 1.0 if MUT != "chain" else 1.5))


def rate_dots():
    """{(solution, D text): {m: Im L}} of the kept solved rates of chain_finite_rates.csv"""
    out = {}
    for r in csv.DictReader(open(os.path.join(HERE, "chain_finite_rates.csv"))):
        if r["keep"] == "1":
            out.setdefault((r["solution"], r["D"]), {})[int(r["m"])] = float(r["Im"])
    return out


def twin_block(eig, s, w, Cp, Cm):
    """the 2 x 2 block of the tone s (family mu = 1, L = 2 + s - i w) and its conjugate twin conj(s) (family mu = -1) coupled through the harmonics +-2 of c: (V12 V21, the two L)"""
    ev, vl, vr = eig
    i = int(np.argmin(abs(ev - s)))
    j = int(np.argmin(abs(ev - s.conjugate())))
    v12 = (vl[:, i].conj() @ Cp @ vr[:, j]) / (vl[:, i].conj() @ vr[:, i])
    v21 = (vl[:, j].conj() @ Cm @ vr[:, i]) / (vl[:, j].conj() @ vr[:, j])
    if MUT == "twin":
        v21 = -v21
    d1, d2 = ev[i] - 1j * w, ev[j] + 1j * w
    mid, half = (d1 + d2) / 2, np.sqrt(((d1 - d2) / 2) ** 2 + v12 * v21)
    return v12 * v21, SHIFT + mid + half, SHIFT + mid - half


def dots_avg(bg, w, nd):
    """the first nd averaged dots in the order of Im L (growth above 2.05): [(b, Im of the block's pair, P)] with b = Im s - omega"""
    tones = sorted([z for z in avg_tones(bg) if z.real > 0.05 and z.imag > w], key=lambda z: z.imag)[:nd]
    if len(tones) < nd:
        return None
    eig = sl.eig(bg.H0(), left=True, right=True)
    Cp, Cm = bg.coupling(2), bg.coupling(-2)
    out = []
    for z in tones:
        P, La, Lb = twin_block(eig, z, w, Cp, Cm)
        out.append((z.imag - w, abs(La.imag), P))
    return out


def chain_P(dd):
    """(h0, P0, hb, Pb): Im of dot 1 from the polynomial through dots 2 and up (degree at most 3) of the tones alone and of the twin blocks, and h^2 - Im(dot 1)^2 of each"""
    sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
    import la
    nan = float("nan")
    if len(dd) < 3:
        return nan, nan, nan, nan
    ms = np.arange(2, len(dd) + 1, dtype=float)
    deg = min(len(ms) - 1, 3)
    ex = lambda y: float(np.polyval(la.polyfit(ms[:deg + 1], np.array(y[:deg + 1]), deg), 1.0 if MUT != "chain" else 1.5))
    h0, hb = ex([q[0] for q in dd[1:]]), ex([q[1] for q in dd[1:]])
    return h0, h0 * h0 - dd[0][0] ** 2, hb, hb * hb - dd[0][1] ** 2


def twin_cmd():
    """the first pair of the averaged tone s alone (one harmonic, sq_avg = Im L^2), with its conjugate twin in a 2 x 2 block (P = V12 V21, sq_blk = sq_avg - P), the one-tone second order (sq_pt2)
    and the full stack (sq_full), beside the solved P = h^2 - sq_solved of the chain of dots 2 and up (h = Im of dot 1 from the polynomial in the dot number)"""
    sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
    d = os.path.expanduser(KW.get("states", "~/Source/out-fintones/states"))
    sols = KW.get("solutions", "456").replace(",", "")
    rd = rate_dots()
    paths = {}
    for k, ps in state_paths(d, sols).items():
        for q in ps:
            nm = os.path.basename(q)
            paths[(k, "inf" if nm[0] == "n" else nm.split("_")[1][1:])] = q
    rows = []
    for r in csv.DictReader(open(KW.get("forecast", os.path.join(HERE, "mode_tones_finite_forecast.csv")))):
        if r["solution"] not in sols or r["stack_kind"] != "pair" or float(r["dsq_J12"]) > float(KW.get("maxd", 1e-3)):
            continue
        J, w = int(r["J"]), float(r["omega"])
        bg = Bg(paths[(r["solution"], r["D"])], J, "inf" if r["D"] == "inf" else r["D"])
        ref = complex(float(r["stack_mean"]), abs(float(r["L1_Im"])))
        want = [complex(ref.real - SHIFT, w + ref.imag), complex(ref.real - SHIFT, w - ref.imag)]
        cand = [z for z in avg_tones(bg) if z.real > 0.05]
        s1 = min(cand, key=lambda z: min(abs(z - q) for q in want), default=None)
        gap = min(abs(s1 - q) for q in want) if s1 is not None else float("nan")
        nan = float("nan")
        nd = int(r["solution"]) - 1
        dd = dots_avg(bg, w, nd)
        if s1 is None or gap > 0.3 or dd is None:
            P, La, Lb = complex(nan), complex(nan), complex(nan)
            h0 = hb = P0 = Pb = nan
        else:
            P, La, Lb = dd[0][2], None, None
            h0, P0, hb, Pb = chain_P(dd)
        dots = rd.get((r["solution"], r["D"])) or {}
        h = chain_h(dots) if len(dots) >= 3 else None
        sqa = (s1.imag - w) ** 2 if s1 is not None else nan
        rows.append(dict(solution=r["solution"], D=r["D"], omega=w, J=J, gap_ref=gap, sq_avg=sqa, P_Re=P.real, P_Im=P.imag, sq_blk=sqa - P.real if MUT != "sign" else sqa + P.real,
                         h0=h0, P0=P0, hb=hb, Pb=Pb, sq_pt2=float(r["pt2_Im"]) ** 2, sq_full=float(r["stack_sq"]),
                         n_dots=len([m for m in dots if m >= 2]) if h is not None else 0, h_chain=h if h is not None else nan, sq_solved=dots[1] ** 2 if h is not None and 1 in dots else nan,
                         P_solved=h * h - dots[1] ** 2 if h is not None and 1 in dots else nan))
        say(" ".join(f"{k} {v:.4f}" if isinstance(v, float) else f"{k} {v}" for k, v in rows[-1].items() if k != "omega"))
    out = KW.get("out", os.path.join(HERE, "mode_tones_finite_twin.csv"))
    with open(out, "w", newline="") as h:
        wr = csv.DictWriter(h, TCOLS)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.6f}" if isinstance(v, float) else v) for k, v in r.items()})
    say(f"wrote {out}")


DCOLS = ["solution", "D", "dot", "J", "b_avg", "b_blk", "P_Re", "P_Im", "h0", "P0", "hb", "Pb"]


def twin_dots_cmd():
    """the twin block of every averaged dot m = 1 .. k - 1 of the states given (--states=DIR, --solutions=, --J=): b = Im L of the tone alone, b_blk with the twin, P = V12 V21"""
    d = os.path.expanduser(KW.get("states", "~/Source/out-fintones/states_inf"))
    rows = []
    for k in KW.get("solutions", "2,3,4,5,6,7,8,9,10").split(","):
        q = os.path.join(d, f"n{k}.txt")
        for J in (int(KW.get("J", 90)), int(KW.get("J", 90)) + 20):
            bg = Bg(q, J, "inf")
            dd = dots_avg(bg, bg.w, int(k) - 1)
            if dd is not None:
                break
        if dd is None:
            say(f"solution {k}: fewer than {int(k) - 1} converged dots at J {J}")
            continue
        ch = chain_P(dd)
        for m, (b, bb, P) in enumerate(dd, 1):
            rows.append(dict(solution=k, D="inf", dot=m, J=J, b_avg=b, b_blk=bb, P_Re=P.real, P_Im=P.imag, **(dict(zip(("h0", "P0", "hb", "Pb"), ch)) if m == 1 else {})))
            say(f"solution {k} dot {m} J {J} b {b:.4f} b_blk {bb:.4f} P {P.real:+.4f}{P.imag:+.4f}i")
    out = KW.get("out", os.path.join(HERE, "mode_tones_finite_twin_dots.csv"))
    with open(out, "w", newline="") as h:
        wr = csv.DictWriter(h, DCOLS)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.6f}" if isinstance(v, float) else v) for k, v in r.items()})
    for r in rows:
        if r["dot"] == 1 and "h0" in r:
            say(f"solution {r['solution']} chain: h0 {r['h0']:.4f} P0 {r['P0']:+.4f} | with the twin block h {r['hb']:.4f} P {r['Pb']:+.4f}")
    say(f"wrote {out}")


def main():
    cmd = ARGS[0] if ARGS else ""
    if cmd == "tones":
        tones_cmd()
    elif cmd == "forecast":
        forecast_cmd()
    elif cmd == "score":
        score_cmd()
    elif cmd == "twin_dots":
        twin_dots_cmd()
    elif cmd == "twin":
        twin_cmd()
    elif cmd == "check":
        check_cmd()
    elif cmd == "high":
        high_cmd()
    elif cmd == "merge":
        merge_cmd()
    elif cmd == "forms":
        forms_cmd()
    elif cmd == "slopes":
        slopes_cmd()
    elif cmd == "ablate":
        ablate_cmd()
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
