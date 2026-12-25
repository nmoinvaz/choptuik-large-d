#!/usr/bin/env python3
"""stokes_link.py: the convergent center series against the inner Stokes jump, at M = 1 and M = 3 (#364, #361).

Three things are measured (proof/A_stokes_link.md section 5), with the series of conv_mp.py (python-flint, PREC bits)
and the lateral Stokes jump of ../inner_stokes/lateral_np.py (double precision, no late coefficients):

  1. at the zero of the convergent-series system (closure D_(J+1) = 0, solved to 2^(-0.9 PREC)) the series' radius:
     the ratio of consecutive coefficients stays near 1/rho (rho 0.10 at M = 1), and it does not grow like 2 j;
  2. at points a relative delta off the zero (no closure) the coefficients grow like 2^j Gamma(j + gamma_k), gamma_k = 1/2 -
     E_k/2 for the eigenvalues E_k of -2 i w diag(nu) + 2 T(F^2) (inner_borel/inner_stokes.py transport_modes), with
     amplitudes a_k; the fit's residual is the check that the exponents are right;
  3. the lateral jump JD_1 of the first harmonic at the same points is a fixed linear combination of the a_k: JD_1(p) = sum_k
     kappa_k a_k(p) with kappa_k independent of p (the fast solutions at the matching radius r1 do not depend on the
     point to first order). The misfit over the points must be of order delta. At the zero itself JD_1 is zero to the
     lateral code's accuracy.

The numbers are midpoints in float64 after the series; the series are exact to PREC bits (error of no concern beside the
fit). Needs no 80-bit longdouble.

    stokes_link.py 1 data/stokes_link.csv --prec=1200                    about 4 min; writes the M = 1 rows
    stokes_link.py 3 data/stokes_link.csv --prec=1500 --J=300 --nc=13 --cache=Z3.json    about 1 h (zero 25 min, then 20 points); rows of the other M in the file are kept
    options: [--Jz=200] [--J=260] [--nc=7] [--cache=ZEROS.json] [--deltas=1e-3,1e-4] [--r1=0.25] [--mutate=sign|shuffle|sum]; exit 1 when a criterion fails

M is 1 or 3. --mutate=sign flips the sign of the exponents (gamma = 1/2 + E/2): criterion C2 must fail.
--mutate=shuffle pairs each point's amplitudes with the jump of another point: criterion C3 must fail.
--mutate=sum sums the series of a point 1e-3 off the zero in C9: it must fail."""
import csv
import math
import os
import sys
import time

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
sys.path.insert(0, os.path.join(here, "..", "inner_stokes"))
import mpmath as mp
import numpy as np
from flint import acb, arb, ctx

from conv import ZEROS
from conv_mp import Series, W0 as W0_arb, rate, float_key

NAME = {1: "first1", 3: "first"}


def zero(M, prec, Jz):
    """the zero of the closed system at depth Jz, from conv.py's start, Newton to 2^(-0.9 prec)"""
    _, A, w, H = ZEROS[NAME[M]]
    s = Series(M, arb(0)); D0 = [acb(0, -arb(A))] + [acb(c, -b) for b, c in H]; w = arb(w) * W0_arb()
    tol = arb(2) ** (-int(0.9 * ctx.prec))
    for J in list(range(30, Jz, 30)) + [Jz]:
        D0, w, D, ls = s.newton(D0, w, J, it=40, tol=tol)
        if ls > -0.9 * ctx.prec * 0.30103 + 5: raise SystemExit(f"zero: Newton stopped at 1e{ls:.0f} at J = {J}")
    return s, D0, w, D


def zeros_cached(M, prec, Jz, cache):
    """the zeros at closure depths Jz and Jz - 40 and their series; with a cache file the zeros (not the series) are read from it,
    or written to it when it is missing (the zero at M = 3 takes about 25 min)"""
    import json
    s = Series(M, arb(0)); out = {}
    if cache and os.path.exists(cache):
        q = json.load(open(cache)); assert q["M"] == M and q["prec"] == prec and q["Jz"] == Jz, "cache is for another run"
        for k in ("a", "b"):
            out[k] = ([acb(arb(x), arb(y)) for x, y in q[k]["D0"]], arb(q[k]["w"]))
    else:
        _, D0, w, _ = zero(M, prec, Jz); _, D02, w2, _ = zero(M, prec, Jz - 40)
        out = {"a": (D0, w), "b": (D02, w2)}
        if cache:
            dg = int(prec * 0.30103)
            json.dump(dict(M=M, prec=prec, Jz=Jz, **{k: dict(D0=[[x.real.str(dg, radius=False), x.imag.str(dg, radius=False)] for x in v[0]], w=v[1].str(dg, radius=False)) for k, v in out.items()}), open(cache, "w"))
    (D0, w), (D02, w2) = out["a"], out["b"]
    return s, D0, w, s.run(D0, w, Jz), D02, w2, s.run(D02, w2, Jz - 40)


def top(D, j):
    """largest |D_(j, mu)| over the odd harmonics"""
    return max(float(abs(x).mid().log() / arb(10).log()) for x in D.val[j] if x != 0)


def harm(D, j, mu): return D.val[j][mu + 2 * D.L]


def tomp(x): return mp.mpc(mp.mpf(x.real.str(mp.mp.dps, radius=False)), mp.mpf(x.imag.str(mp.mp.dps, radius=False)))


def transport(D0, w, M, project=True):
    """eigenvalues and eigenvectors of T = -2 i w diag(nu) + 2 [F^2], F_mu = D_(0, mu) / 2, odd nu; the truncated model keeps
    the harmonics of F^2 up to M + 1"""
    nus = list(range(-M, M + 1, 2)); F = {}; w = mp.mpf(w.str(mp.mp.dps, radius=False))
    for k, d in enumerate(D0):
        z = tomp(d) / 2; F[2 * k + 1] = z; F[-(2 * k + 1)] = mp.conj(z)
    F2 = {}
    for a, fa in F.items():
        for b, fb in F.items(): F2[a + b] = F2.get(a + b, 0) + fa * fb
    T = mp.matrix(len(nus), len(nus))
    for i, nu in enumerate(nus):
        for k, nk in enumerate(nus): T[i, k] = 2 * F2.get(nu - nk, 0) if (not project or abs(nu - nk) <= M + 1) else 0
        T[i, i] += -2j * w * nu
    E, V = mp.eig(T)
    return nus, E, V


def fit(seq, gam, j0, j1, nc):
    """least squares  d_j / 2^j = sum_k sum_m a_(k,m) Gamma(j + gam_k - m), j0 <= j <= j1. Returns a_(k,0), the relative residual"""
    cols = [(k, m) for k in range(len(gam)) for m in range(nc + 1)]; ref = lambda j: mp.gamma(j + mp.re(gam[0]))
    rows, rhs = [], []
    for j in range(j0, j1 + 1):
        sc = 1 / ref(j); rows.append([mp.gamma(j + gam[k] - m) * sc for k, m in cols]); rhs.append(seq[j] / mp.mpf(2) ** j * sc)
    A = mp.matrix(rows); b = mp.matrix(rhs); x = mp.qr_solve(A, b)[0]
    r = A * x - b; res = max(abs(r[i]) / abs(b[i]) for i in range(len(rhs)))
    return [x[cols.index((k, 0))] for k in range(len(gam))], float(res)


def lateral(M, w, D0, r1):
    """the first harmonic of the lateral jump of D at real xi = r1 (lateral_np.py), for F from the free data"""
    from lateral_np import jump, Fharm
    A = -float(D0[0].imag.mid()); B3 = -float(D0[1].imag.mid()) if M > 1 else 0.0; C3 = float(D0[1].real.mid()) if M > 1 else 0.0
    d0 = mp.mp.dps
    R, JD, JS, err = jump(M, float(w.mid()), Fharm(A, B3, C3), r1=r1); mp.mp.dps = d0     # lateral.py sets its own precision
    return complex(JD[1]), complex(JD[M]) if M > 1 else None


def lateral_D(M, w, D0, r1):
    """D^+_1 at real xi = r1: lateral_np.jump's integration (ray arg xi = 3 pi/8 from the series, then the arc to the real axis), whose
    state is read before the jump is formed. D there is y = sum_j D_(j,mu) xi^(2j+1)"""
    from lateral_np import series_data, NP, Fharm
    A = -float(D0[0].imag.mid()); B3 = -float(D0[1].imag.mid()) if M > 1 else 0.0; C3 = float(D0[1].real.mid()) if M > 1 else 0.0
    d0 = mp.mp.dps; wf = float(w.mid()); r0 = 0.1 if M <= 1 else 0.085; phi0 = 3 * np.pi / 8
    Y0, jt, err = series_data(Fharm(A, B3, C3), wf, M, r0 * np.exp(1j * phi0), True)
    nm = NP(M, wf, True); Y = nm.path(Y0, [("ray", phi0, r0, r1), ("arc", r1, phi0, 0.0)]); mp.mp.dps = d0
    return complex(Y[list(nm.odd).index(1)])


def points(M, D0, w, deltas):
    """(tag, delta, D0', w'): relative moves of omega and of each real coordinate of the free data"""
    out = []
    coords = [("w", None)] + [(f"D{k}{p}", (k, p)) for k in range(len(D0)) for p in ("re", "im") if not (k == 0 and p == "re")]
    for d in deltas:
        d = arb(d)
        def move(c, t, c2=None, t2=None):
            D1, w1 = list(D0), w
            for cc, tt in ((c, t), (c2, t2)):
                if cc is None: continue
                if cc[0] == "w": w1 = w * (1 + tt)
                else:
                    k, p = cc[1]; z = D1[k]; D1[k] = acb(z.real * (1 + tt), z.imag) if p == "re" else acb(z.real, z.imag * (1 + tt))
            return D1, w1
        for c in coords:
            for sg in (1, -1):
                D1, w1 = move(c, sg * d); out.append((f"{c[0]}{'+' if sg > 0 else '-'}", float(d), D1, w1))
        D1, w1 = move(coords[0], 2 * d); out.append(("w+2", float(d), D1, w1))
        D1, w1 = move(coords[0], d, coords[1], d); out.append((f"w+{coords[1][0]}+", float(d), D1, w1))
    return out


def main():
    a = [x for x in sys.argv[1:] if not x.startswith("--")]; kw = dict(x[2:].split("=", 1) for x in sys.argv[1:] if x.startswith("--"))
    M = int(a[0]); out = a[1]; prec = int(kw.get("prec", 1200)); Jz = int(kw.get("Jz", 200)); J = int(kw.get("J", 260)); mut = kw.get("mutate")
    nc = int(kw.get("nc", 7)); cache = kw.get("cache"); skip_points = kw.get("points") == "0"   # --points=0: only the checks at the zero
    deltas = [float(x) for x in kw.get("deltas", "1e-3,1e-4").split(",")]; r1 = float(kw.get("r1", 0.25))
    ctx.prec = prec; mp.mp.dps = 450; rows = []; fails = []; t0 = time.time()
    def add(kind, point, delta, quantity, value): rows.append((M, kind, point, delta, quantity, value))
    def check(name, ok, text):
        print(("ok   " if ok else "FAIL ") + name + ": " + text, flush=True)
        if not ok: fails.append(name)

    s, D0, w, Dz, D02, w2, Dz2 = zeros_cached(M, prec, Jz, cache)
    add("zero", "zero", 0, "omega", w.str(30, radius=False)); add("zero", "zero", 0, "Delta", (2 * arb.pi() / w).str(30, radius=False))
    add("zero", "zero", 0, "A", (-D0[0].imag).str(30, radius=False))
    for j in (40, 60, 80, 100, 120, 140):
        add("zero", "zero", 0, f"log10_top_j{j}", f"{top(Dz, j):.6f}")
    # 1. radius at the zero, and the growth ratio per j
    window = (60, 120)
    ratios = [10 ** (top(Dz, j + 1) - top(Dz, j)) for j in range(window[0], window[1])]
    rho_est = 1 / math.exp(sum(math.log(x) for x in ratios) / len(ratios))
    (b, c), h, ph = rate(Dz, M, 100); add("zero", "zero", 0, "rho_ratio_j60_120", f"{rho_est:.5f}"); add("zero", "zero", 0, "rho_pair_j100", f"{h:.5f}")
    add("zero", "zero", 0, "max_ratio_j60_120", f"{max(ratios):.3f}")
    check("C1 radius at the zero", max(ratios) < 40 and abs(rho_est / h - 1) < 0.2,
          f"ratio of consecutive coefficients at most {max(ratios):.1f} for j 60..120 (2 j would be 120..240); rho {rho_est:.4f} from the ratios, {h:.4f} from the pair fit")
    # the zero at another closure depth: the coefficients below 100 agree
    dz = max(float(abs(harm(Dz, j, 1) / harm(Dz2, j, 1) - 1).mid()) for j in range(0, 100))
    add("zero", "zero", 0, "closure_depth_change_j_lt_100", f"{dz:.3e}")
    check("C0 closure depth", dz < 1e-20, f"coefficients j < 100 of closures {Jz} and {Jz - 40} differ by {dz:.1e}")

    # the same series from independent code (inner_borel/inner_series.py, its own recursion) and the certified boxes
    sys.path.insert(0, os.path.join(here, "..", "inner_borel"))
    from inner_series import series as iseries
    F = {}
    for k, d in enumerate(D0): F[2 * k + 1] = d / 2; F[-(2 * k + 1)] = d.conjugate() / 2
    keep = ctx.prec; dd, _, _ = iseries(F, acb(w), 30, M + 1, prec=prec); ctx.prec = keep
    dev = max(float_key(abs(dd[j][1 + M + 1].mid() - harm(Dz, j, 1).mid()) / abs(harm(Dz, j, 1).mid())) for j in range(1, 31))   # midpoints: the radii of the ball arithmetic would hide the difference   # log10, the difference is below float64's range
    same = dev < -1e8                                                  # float_key gives -1e9 for an exact zero
    add("zero", "zero", 0, "series_vs_inner_series_j1_30_log10", "identical" if same else f"{dev:.1f}")
    check("C7 same series", dev < -30, f"D_(j,1), j = 1..30, from conv_mp and from inner_borel/inner_series.py: " + (f"identical to the last bit at {prec} bits" if same else f"relative difference 1e{dev:.0f}"))
    box = {1: dict(A=("2.54214804761338", "2.54214804761975"), wf=("0.776994013607438", "0.776994013612010")),      # A_certify.md 11.7
           3: dict(A=("2.72647588563034", "2.72647588563142"), wf=("1.01560309485744", "1.01560309485803"))}[M]    # A_M.md 630-642
    wf = w / W0_arb(); Az = -D0[0].imag
    inA = arb(box["A"][0]) <= Az <= arb(box["A"][1]); inw = arb(box["wf"][0]) <= wf <= arb(box["wf"][1])
    add("zero", "zero", 0, "wf", wf.str(20, radius=False)); add("zero", "zero", 0, "in_certified_box", str(bool(inA and inw)))
    check("C8 certified box", bool(inA and inw), f"A {Az.str(16, radius=False)} in {box['A']}: {bool(inA)}; omega/omega_inf {wf.str(15, radius=False)} in {box['wf']}: {bool(inw)}")
    # direction 1 at the zero, head on: y+ by integration is the sum of the convergent series at u = r1^2 (inside the radius)
    Dc = Dz if mut != "sum" else s.run(D0, w * (1 + arb("1e-3")), Jz)       # mutation: the series of a point off the zero (divergent)
    ssum = sum((harm(Dc, j, 1) * arb(r1) ** (2 * j + 1) for j in range(0, 121)), acb(0)); yp = lateral_D(M, w, D0, r1)
    dif = abs(yp - complex(ssum.real.mid(), ssum.imag.mid())) / abs(yp)
    add("zero", "zero", 0, "yplus_1_lateral", f"{yp.real:.12e}{yp.imag:+.12e}j"); add("zero", "zero", 0, "yplus_1_series_sum", f"{complex(ssum.real.mid(), ssum.imag.mid()).real:.12e}{complex(ssum.real.mid(), ssum.imag.mid()).imag:+.12e}j")
    add("zero", "zero", 0, "yplus_vs_series_sum_rel", f"{dif:.3e}")
    check("C9 y+ is the sum of the series", dif < 1e-7, f"at the zero, y+_1(xi = {r1}) by integration against the series summed to j = 120 at u = {r1 ** 2}: relative difference {dif:.1e}")
    zf = os.path.join(here, "..", "inner_stokes", "data", "zeros_by_M.csv")
    with open(zf) as f: zr = list(csv.DictReader(f))
    for r in zr:
        if r["ratio_F"]: add("strip", f"M{r['M']}", 0, "ratio_F", r["ratio_F"]); add("strip", f"M{r['M']}", 0, "strip_rate_per_unit_theta", f"{-0.5 * math.log(float(r['ratio_F'])):.4f}")
    add("strip", "needed", 0, "pi_omega_over_2", f"{math.pi * float(w.mid()) / 2:.4f}")

    # 2. and 3. off-zero points
    if skip_points: print("points skipped" + ("; FAILED: " + ", ".join(fails) if fails else ""), flush=True); sys.exit(1 if fails else 0)
    pts = points(M, D0, w, deltas); res = []
    t1 = time.time()
    for tag, d, D1, w1 in pts:
        D = s.run(D1, w1, J)
        nus, E, V = transport(D1, w1, M); sgn = -1 if mut == "sign" else 1
        gam = [mp.mpf(1) / 2 - sgn * E[k] / 2 for k in range(len(nus))]
        order = sorted(range(len(nus)), key=lambda k: (mp.im(gam[k]), mp.re(gam[k]))); gam = [gam[k] for k in order]; Es = [E[k] for k in order]
        seq = [tomp(harm(D, j, 1)) for j in range(J + 1)]
        am, rs = fit(seq, gam, J - 70, J, nc); am2, rs2 = fit(seq, gam, J - 100, J - 30, nc)
        shift = max(float(abs(x - y) / abs(x)) for x, y in zip(am, am2))                       # per mode: a weak mode (1e-7 of the largest) is conditioned only to about 1e-4
        shift_abs = float(max(abs(x - y) for x, y in zip(am, am2)) / max(abs(x) for x in am))   # relative to the largest amplitude
        gr = [10 ** (top(D, j + 1) - top(D, j)) / j for j in (100, 150, 200, 250)]
        jd, jd3 = lateral(M, w1, D1, r1)
        res.append((tag, d, am, rs, shift, jd, jd3, gr, gam, Es, shift_abs))
        pn = f"{tag}@{d:g}"
        add("point", pn, d, "fit_residual", f"{rs:.3e}"); add("point", pn, d, "window_shift", f"{shift:.3e}"); add("point", pn, d, "window_shift_vs_largest", f"{shift_abs:.3e}")
        for k, x in enumerate(am): add("point", pn, d, f"a{k}", f"{complex(x).real:.12e}{complex(x).imag:+.12e}j")
        add("point", pn, d, "JD1", f"{jd.real:.12e}{jd.imag:+.12e}j")
        for j, g in zip((100, 150, 200, 250), gr): add("point", pn, d, f"ratio_per_j{j}", f"{g:.4f}")
        print(f"  {pn}: fit residual {rs:.1e}, window shift {shift:.1e} ({shift_abs:.1e} of the largest amplitude), |JD1| {abs(jd):.3e}, |a| {[f'{abs(complex(x)):.2e}' for x in am]}, ratio/j at 250 {gr[-1]:.3f}  {time.time() - t1:.0f} s", flush=True)
    for k, g in enumerate(res[0][8]): add("exponent", "w+", deltas[0], f"gamma{k}", f"{complex(g).real:.10f}{complex(g).imag:+.10f}j")
    # exponents against a free fit of the leading growth: the real part of gamma against the log-slope
    worst = max(r[3] for r in res)
    wshift = max(r[10] for r in res)      # the residual alone is no test: 16 free amplitudes fit any smooth sequence on a narrow window; the amplitudes' change between two windows is
    check("C2 exponents", worst < 1e-6 and wshift < 1e-9, f"late coefficients fit with the predicted gamma_k: worst relative residual {worst:.1e}, worst change of the amplitudes between the windows j {J - 70}..{J} and {J - 100}..{J - 30} ({nc} corrections), relative to the largest amplitude, {wshift:.1e} (per mode {max(r[4] for r in res):.1e}), over {len(res)} points")
    g = [r[7][-1] for r in res if r[1] == deltas[0]]
    check("C1b growth off the zero", min(g) > 1.5, f"ratio/j at j = 250 at {deltas[0]:g} off the zero: {min(g):.3f} to {max(g):.3f}")

    # linearity along omega
    def amp(tag, d): return next(r for r in res if r[0] == tag and r[1] == d)
    if len(deltas) > 1:
        ra = abs(complex(amp("w+", deltas[0])[2][-1])) / abs(complex(amp("w+", deltas[1])[2][-1])); add("link", "w+", 0, "amp_ratio_big_over_small", f"{ra:.4f}")
        check("C4 linear in delta", abs(ra / (deltas[0] / deltas[1]) - 1) < 0.05, f"|a({deltas[0]:g})| / |a({deltas[1]:g})| = {ra:.3f}, expected {deltas[0] / deltas[1]:.1f} within 5%")
    # the lateral jump at the zero
    jz, _ = lateral(M, w, D0, r1); jref = abs(amp("w+", deltas[0])[5]); add("link", "zero", 0, "JD1_zero_over_off", f"{abs(jz) / jref:.3e}")
    check("C6 jump at the zero", abs(jz) / jref < 1e-6, f"|JD1| at the zero / at the first point: {abs(jz) / jref:.1e}")
    # kappa fit, one delta at a time
    for d in deltas:
        sel = [r for r in res if r[1] == d]; K = len(sel[0][2])
        # columns: a_k times r1^E_k, the fast solution of eigenvalue E_k at the matching radius
        Amat = np.array([[complex(x) * complex(mp.exp(e * mp.log(r1))) for x, e in zip(r[2], r[9])] for r in sel]); b = np.array([r[5] for r in sel])
        if mut == "shuffle": b = np.roll(b, 1)
        # kappa_k complex and fixed; the factor r1^E_k of the fast solutions at the matching radius is in the columns
        kap, *_ = np.linalg.lstsq(Amat / np.abs(b)[:, None], b / np.abs(b), rcond=None)
        mis = np.abs(Amat @ kap - b) / np.abs(b); loo = []
        for i in range(len(sel)):
            m = np.arange(len(sel)) != i; k2, *_ = np.linalg.lstsq(Amat[m] / np.abs(b[m])[:, None], b[m] / np.abs(b[m]), rcond=None); loo.append(abs(Amat[i] @ k2 - b[i]) / abs(b[i]))
        add("link", f"all@{d:g}", d, "misfit_max", f"{mis.max():.3e}"); add("link", f"all@{d:g}", d, "misfit_leave_one_out_max", f"{max(loo):.3e}")
        for k in range(K): add("link", f"all@{d:g}", d, f"kappa{k}", f"{kap[k].real:.8e}{kap[k].imag:+.8e}j")
        print(f"  delta {d:g}: {len(sel)} points, {K} kappas, misfit max {mis.max():.2e}, leave-one-out max {max(loo):.2e}", flush=True)
        if d == deltas[0]: m0 = mis.max(), max(loo)
        else: m1 = mis.max(), max(loo)
    check("C3 link", m0[1] < 3e-2, f"leave-one-out misfit of JD_1 = sum kappa_k a_k at delta {deltas[0]:g}: {m0[1]:.1e}")
    if len(deltas) > 1: check("C3b order delta", m1[1] < 0.3 * m0[1], f"leave-one-out misfit {m1[1]:.1e} at delta {deltas[1]:g}, {m0[1]:.1e} at {deltas[0]:g}")
    old_rows = []                                                      # one CSV for every M: rows of the other M are kept
    if os.path.exists(out):
        with open(out, newline="") as f: old_rows = [r for r in list(csv.reader(f))[1:] if int(r[0]) != M]
    with open(out, "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["M", "kind", "point", "delta", "quantity", "value"]); wr.writerows(sorted(old_rows + [list(r) for r in rows], key=lambda r: int(r[0])))
    print(f"wrote {out}; {time.time() - t0:.0f} s; " + ("FAILED: " + ", ".join(fails) if fails else "all criteria pass"), flush=True)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
