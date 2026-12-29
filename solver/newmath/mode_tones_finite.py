#!/usr/bin/env python3
"""mode_tones_finite.py: the tones of the echo-averaged background at finite D (#1326; notes/MODE_TONES_FINITE_D.md).

The averaged equation is that of a scalar test field on the background (l = 0 of mode_tensor.py), with the echo mean c0 of c, at e = 1/(D - 2):
    (lam' + 2 theta) chi = c0 Q,   (lam' + 1 + 2 theta) Q = (1 + e (2 theta + 1)) 2 c0 chi_u,        L = 2 + lam' - i omega,
on the powers of v = u/(u + a), theta = u d/du. At e = 0 it is the equation of mode_tones.py. The harmonics 2d of c couple the families of the tone.

    mode_tones_finite.py tones STATE... [--J=60 --K=6 --D=D --tol=3e-3]      per state: averaged tones, second-order tone of the first pair, harmonic stack
    mode_tones_finite.py check [--states=DIR --J=60]                            checks and controls; exit 1 when one fails
    mode_tones_finite.py forecast --states=DIR --out=FILE [--solutions=2,3,4,5] [--J=100 --K=6]
                                                                                 mode_tones_finite_forecast.csv: one row per state of chain_finite_rates.csv (written before the scoring)
    mode_tones_finite.py score --forecast=FILE --out=FILE                       mode_tones_finite_table.csv: forecast against the solved rows of chain_finite_rates.csv / chain_finite_pairs.csv
    mode_tones_finite.py ablate STATE... [--J= --M=]                            the full operator of mode_finite.py with its feedback terms switched on one at a time

Controls (--mutate=): c1 (c0 = 1), half (c0/2), sign (second-order term of the wrong sign, mode_tones.py's), ecoef (drops the e terms of the operator), shift (L = lam' + 1 - i omega).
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


def avg_tones(bg, tol=3e-3, step=8):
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
    return sorted(good, key=lambda z: z.imag)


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


def classify(L, w):
    """(front, kind, L1, L2) of a stack spectrum: tones folded to |Im| <= omega / 2, the real one nearest 2 is the front, the first pair is the complex tone of lowest Re above 1.5,
    else the two lowest other real tones"""
    L = L[np.isfinite(L)]
    L = L[np.abs(L.imag) <= w * 1.0001]
    im = ((L.imag + w / 2) % w) - w / 2
    t = sorted({(round(a, 5), round(abs(b), 5)) for a, b in zip(L.real, im) if 1.5 < a < 3.6})
    real = [a for a, b in t if b < 2e-3]
    cx = [(a, b) for a, b in t if b >= 2e-3]
    front = min(real, key=lambda a: abs(a - 2)) if real and min(abs(a - 2) for a in real) < 0.05 else float("nan")
    rest = [a for a in real if abs(a - front) > 5e-3] if front == front else real
    if cx:
        a, b = min(cx)
        return front, "pair", complex(a, b), complex(a, -b)
    if len(rest) >= 2:
        return front, "real", complex(rest[0]), complex(rest[1])
    return front, "none", complex("nan"), complex("nan")


def mean_sq(kind, L1, L2):
    if kind == "none":
        return float("nan"), float("nan")
    return ((L1.real + L2.real) / 2, (L1.imag ** 2 if kind == "pair" else -(((L1 - L2) / 2).real ** 2)))


def cone_x():
    out = {}
    for r in csv.DictReader(open(os.path.join(HERE, "cone_law_J.csv"))):
        out[(r["solution"], r["D"])] = float(r["x"])
    return out


FCOLS = ["solution", "D", "e", "omega", "x", "avg_Re", "avg_Im", "pt2_Re", "pt2_Im", "stack_front", "stack_kind", "L1_Re", "L1_Im", "L2_Re", "L2_Im", "stack_mean", "stack_sq", "J", "K"]


def forecast_row(path, J, K, D=None):
    bg = Bg(path, J, D)
    name = os.path.basename(path)
    sol, dtxt = name.split("_")[0][1:], name.split("_")[1][1:]
    t = avg_tones(bg)
    cand = [z for z in t if 0.1 < z.real < 1.2 and z.imag > 0.3 * bg.w]
    s1 = min(cand, key=lambda z: z.imag) if cand else None
    nan = complex("nan")
    a = complex(SHIFT + s1.real, s1.imag - bg.w) if s1 is not None else nan
    p = pt2(bg, s1) if s1 is not None else nan
    p = complex(SHIFT + p.real, p.imag - bg.w) if s1 is not None else nan
    front, kind, L1, L2 = classify(stack(bg, K), bg.w)
    mean, sq = mean_sq(kind, L1, L2)
    return dict(solution=sol, D=dtxt, e=bg.e, omega=bg.w, x=cone_x().get((sol, dtxt), ""), avg_Re=a.real, avg_Im=a.imag, pt2_Re=p.real, pt2_Im=p.imag, stack_front=front, stack_kind=kind,
                L1_Re=L1.real, L1_Im=L1.imag, L2_Re=L2.real, L2_Im=L2.imag, stack_mean=mean, stack_sq=sq, J=J, K=K)


def _job(a):
    return forecast_row(*a)


def state_paths(d, sols):
    out = []
    for f in sorted(os.listdir(d)):
        if f.endswith(".txt") and f[0] == "s" and f[1] in sols:
            out.append(os.path.join(d, f))
    return sorted(out, key=lambda q: (os.path.basename(q)[1], float(os.path.basename(q).split("_")[1][1:])))


def forecast_cmd():
    import concurrent.futures as cf
    import multiprocessing as mp
    d = os.path.expanduser(KW.get("states", "~/Source/out-fintones/states"))
    sols = KW.get("solutions", "23456").replace(",", "")
    J, K = int(KW.get("J", 60)), int(KW.get("K", 6))
    paths = state_paths(d, sols)
    say(f"{len(paths)} states, J {J}, K {K}, procs {KW.get('procs', 3)}")
    with cf.ProcessPoolExecutor(int(KW.get("procs", 3)), mp_context=mp.get_context("spawn")) as ex:
        rows = list(ex.map(_job, [(q, J, K) for q in paths]))
    out = KW.get("out", os.path.join(HERE, "mode_tones_finite_forecast.csv"))
    with open(out, "w", newline="") as h:
        wr = csv.DictWriter(h, FCOLS)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.9f}" if isinstance(v, float) else v) for k, v in r.items()})
    for r in rows:
        say(f"s{r['solution']} D {r['D']:>9} {r['stack_kind']:5s} front {r['stack_front']:.5f} mean {r['stack_mean']:.5f} sq {r['stack_sq']:+.5f}   avg {r['avg_Re']:.5f}{r['avg_Im']:+.5f}i")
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


SCOLS = ["solution", "D", "x", "kind_solved", "front_solved", "mean_solved", "sq_solved", "front_avg", "mean_avg", "sq_avg", "miss_mean_avg", "miss_sq_avg", "mean_pt2", "sq_pt2", "miss_mean_pt2", "miss_sq_pt2",
         "kind_stack", "front_stack", "mean_stack", "sq_stack", "miss_front_stack", "miss_mean_stack", "miss_sq_stack", "source"]


def score_cmd():
    sv = solved_rows()
    rows = []
    for r in csv.DictReader(open(KW.get("forecast", os.path.join(HERE, "mode_tones_finite_forecast.csv")))):
        key = (r["solution"], r["D"])
        if key not in sv:
            continue
        s = sv[key]
        am, asq = float(r["avg_Re"]), float(r["avg_Im"]) ** 2
        pm, psq = float(r["pt2_Re"]), float(r["pt2_Im"]) ** 2
        tm, tsq, tf = float(r["stack_mean"]), float(r["stack_sq"]), float(r["stack_front"])
        rows.append(dict(solution=r["solution"], D=r["D"], x=r["x"], kind_solved=s["kind"], front_solved=s["front"], mean_solved=s["mean"], sq_solved=s["sq"], front_avg=2.0 if MUT != "shift" else 1.0,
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


def main():
    cmd = ARGS[0] if ARGS else ""
    if cmd == "tones":
        tones_cmd()
    elif cmd == "forecast":
        forecast_cmd()
    elif cmd == "score":
        score_cmd()
    elif cmd == "ablate":
        ablate_cmd()
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
