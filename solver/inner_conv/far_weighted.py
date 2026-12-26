#!/usr/bin/env python3
"""far_weighted.py: the far operator of the all-harmonics map in a weighted l2 norm, float64 (#89, proof/A_far_weighted.md).
*numerical evidence*; nothing here is a bound that was run in interval arithmetic.

Scaled coefficients F[p, mu] (coefficient of u^p e^(i mu theta) times r^p) and the norm
    |F|_w^2 = sum |F[p, mu]|^2 w(p, mu)^2,   w = (1 + (p + |mu|)/J0)^s          (J0 = 1: the weight (1 + p + |mu|)^s)
Lemma B of the note: for g supported on p >= j', |f g|_w <= (sup_T |f| + eps_s(f; j')) |g|_w, eps_s(f; j') = sum_m |f(m)|
(exp(s |m|_1/(J0 + j')) - 1), and sup_T is the sup over |u| = r and every theta.  Lemma C (the high powers) turns these into the
bound `bound_high`.  `matrix` builds the far operator K = d Phi on unit vectors at powers >= J + 2 by low_symbol.Far.K, `norm` is
the largest singular value of W K W^-1 on a section, which grows until it stops moving.

    far_weighted.py bound STATE.npz --r=0.04 --J=90 [--s=2 --J0=90]
    far_weighted.py matrix STATE.npz --r=0.04 --J=90 --N=151 --L=14 --nq=60 --nm=7 --procs=3 --out=FILE.npz
    far_weighted.py norm FILE.npz [--s=2 --J0=90]
    far_weighted.py table STATE.npz... --out=FILE.csv [--r=0.04 --J=90 --s=2 --J0=90 --npz=DIR]
    far_weighted.py check [--mutate=weight|diag|commutator|nodc|sup]              exit 1 when a control fails
STATE = conv.py's u_13_90_<D>.npz (raw folder I89-low-dh370/states)."""
import csv
import os
import re
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import low_symbol as ls  # noqa: E402


def weights(N, L, s, J0):
    p = np.arange(N)[:, None]; mu = np.arange(-L, L + 1)[None, :]
    return (1 + (p + np.abs(mu)) / J0) ** s


def wl2(F, W):
    return float(np.sqrt((np.abs(F * W) ** 2).sum()))


def sup_torus(F, Ng=512):
    """sup of |sum F[p, mu] x^p e^(i mu theta)| over |x| = 1: a grid maximum, and a margin that makes it an upper bound
    (Lipschitz constant in each variable is sum |p||F| and sum |mu||F|; half a grid step in each)"""
    N, M = F.shape; L = (M - 1) // 2; A = np.zeros((Ng, Ng), complex)
    for k in range(M): A[:N, (k - L) % Ng] += F[:, k]
    g = float(np.abs(np.fft.ifft2(A) * Ng * Ng).max()); p = np.arange(N)[:, None]; mu = np.arange(-L, L + 1)[None, :]
    lip = float((np.abs(F) * p).sum() + (np.abs(F) * np.abs(mu)).sum())
    return g, g + np.pi / Ng * lip


def eps_s(F, s, J0, j, mutate=None):
    """the commutator term of Lemma B: sum |f(m)| ((1 + |m|_1/(J0 + j))^s - 1)"""
    if mutate == "commutator": return 0.0
    N, M = F.shape; L = (M - 1) // 2; p = np.arange(N)[:, None]; mu = np.arange(-L, L + 1)[None, :]
    return float((np.abs(F) * ((1 + (p + np.abs(mu)) / (J0 + j)) ** s - 1)).sum())


def mult_norm(F, s, J0, j, mutate=None):
    """the multiplier norm of f on vectors supported at p >= j: (upper bound of sup_T |f|) + eps_s"""
    g, up = sup_torus(F)
    return (g if mutate == "sup" else up) + eps_s(F, s, J0, j, mutate)


class Fields:
    """the state's fields (Y, Z, E, c, P) on N powers and harmonics |mu| <= L, as low_symbol.phi gives them"""
    def __init__(s, f, r, N, L=None):
        s.f, s.r, s.N = f, r, N; Y, Z, w, e, st = ls.load_u(f, r, L); s.L = Y.shape[1] // 2
        s.Y = np.vstack([Y, np.zeros((N - Y.shape[0], Y.shape[1]), complex)]); s.w, s.e, s.e1, s.st = w, e, e / (1 - e), st
        s.b = ls.Basis(e, w, N, s.L, r=r); s.Yn, (s.E, s.c, s.Z, s.P) = ls.phi(s.b, s.Y)
        s.res = float(np.abs(s.Yn - s.Y).max()); s.D = 2 + 1 / e
        s.far = ls.Far(s.b, s.Y, s.Z, s.E, s.c, s.P)


def shift_strip(F, sigma):
    """the coefficients of f(x, theta - i sigma): F[p, mu] e^(-sigma mu)"""
    L = (F.shape[1] - 1) // 2
    return F * np.exp(-sigma * np.arange(-L, L + 1))[None, :] if sigma else F


def bound_high(fl, J, s, J0, mutate=None, sigma=0.0, kind="H", jh=None):
    """Lemma C: |d Phi h|_w <= Op |h|_w for h supported at p >= J + 2 (sigma > 0: the one-sided weight e^(-sigma mu), Lemma D).
    Returns a dict with Op and its pieces"""
    r, e, e1 = fl.r, fl.e, fl.e1; jh = J + 2 if jh is None else jh; j = max(jh - 1, 0); mn = lambda F: mult_norm(shift_strip(F, sigma), s, J0, j, mutate)
    if kind == "l1":        # the second program's Lemma 7 in the l1 norm with the weight e^(sigma |mu|): no commutator, no weight on the shifts
        L = fl.L; mn = lambda F: float((np.abs(F) * np.exp(sigma * np.abs(np.arange(-L, L + 1)))[None, :]).sum()); s = 0.0
    mY, mc, mZ, mE = mn(fl.Y), mn(fl.c), mn(fl.Z), mn(fl.E); mPE = mn(fl.P - 2 * fl.E)
    sg = (1 + 1 / (J0 + j)) ** s; ru = r * sg; rh = r * sg / (2 * (jh + 1)); pp = np.arange(j, 3000)
    alpha = float(((1 + e * (2 * pp + 1)) / np.sqrt((2 * pp + 1.0) ** 2 + (0 if jh > J else fl.w ** 2))).max()); alpha = alpha - (e if mutate == "diag" else 0)
    k = 1 + e1 * ru * mE; g = e1 * ru * mPE
    den = 1 - g - k * e * sg * mZ * mY * mc * rh * (0 if mutate == "nodc" else 1)
    if den <= 0: return dict(Op=np.inf, den=den, lead=np.inf, sup_term=np.inf)
    xE = k * (mY + e * sg * mZ * mc) / den; xc = 0.0 if mutate == "nodc" else rh * mc * xE; xZ = (mY * xc + mc) / r
    Op = alpha * (mZ * xc + mc * xZ)
    lead = alpha * mc ** 2 / r
    return dict(Op=Op, lead=lead, den=den, mY=mY, mc=mc, mZ=mZ, mE=mE, mPE=mPE, xE=xE, xc=xc, xZ=xZ, alpha=alpha,
                supc=sup_torus(shift_strip(fl.c, sigma))[0], sup_term=alpha * sup_torus(shift_strip(fl.c, sigma))[0] ** 2 / r)


def product_constant(s, J0, nmax=400):
    """K of |fg|_w <= K |f|_w |g|_w: sup over n of w(n) (sum_m w(m)^-2 w(n - m)^-2)^(1/2), p >= 0 and mu in Z (the sharp
    constant of the Cauchy-Schwarz proof), n up to nmax in power and harmonic; and the proved constant 2^(s + 1/2) |w^-1|_2"""
    P = nmax; Mx = nmax
    p = np.arange(P)[:, None]; mu = np.arange(-Mx, Mx + 1)[None, :]; wi2 = (1 + (p + np.abs(mu)) / J0) ** (-2 * s)
    from scipy.signal import fftconvolve
    conv = fftconvolve(wi2, wi2)[:P, Mx:3 * Mx + 1]
    n_p = np.arange(P)[:, None]; n_mu = np.arange(-Mx, Mx + 1)[None, :]; wn2 = (1 + (n_p + np.abs(n_mu)) / J0) ** (2 * s)
    sharp = float(np.sqrt((wn2 * conv).max())); winv = float(np.sqrt(wi2.sum()))
    return sharp, 2 ** (s + 0.5) * winv, winv


def cmd_bound(a, o):
    s, J0, J, r = float(o.get("s", 2)), float(o.get("J0", 90)), int(o.get("J", 90)), float(o.get("r", 0.04))
    fl = Fields(a[0], r, 151); b = bound_high(fl, J, s, J0, o.get("mutate"))
    print(f"D {fl.D:.1f} r {r} J {J} s {s} J0 {J0}: Op {b['Op']:.4f}  leading alpha mc^2/r {b['lead']:.4f}  sup-term {b['sup_term']:.4f}  den {b['den']:.4f}")
    print({k: round(float(v), 5) for k, v in b.items() if k not in ("Op", "lead", "den")})


_CACHE = {}


def fields_cached(f, r, N, L):
    key = (f, r, N, L)
    if key not in _CACHE: _CACHE.clear(); _CACHE[key] = Fields(f, r, N, L)
    return _CACHE[key]


def column(args):
    f, r, N, L, q, nu = args
    fl = fields_cached(f, r, N, L); h = fl.far.unit(q, nu); return q, nu, fl.far.K(h)


def cmd_matrix(a, o):
    from multiprocessing import Pool
    r, J, N, L = float(o.get("r", 0.04)), int(o.get("J", 90)), int(o.get("N", 151)), int(o.get("L", 14))
    nq, nm = int(o.get("nq", 60)), int(o.get("nm", 7)); jobs = [(a[0], r, N, L, q, nu) for q in range(J + 2, min(J + 2 + nq, N)) for nu in range(1, 2 * nm, 2)]
    t0 = time.time(); cols = {}
    with Pool(int(o.get("procs", 3))) as pool:
        for i, (q, nu, k) in enumerate(pool.imap_unordered(column, jobs, chunksize=4)):
            cols[(q, nu)] = k
            if i % 50 == 0: print(f"[{time.time() - t0:5.0f} s] {i}/{len(jobs)}", flush=True)
    keys = sorted(cols); np.savez(o["out"], keys=np.array(keys), K=np.array([cols[k] for k in keys]), r=r, J=J, N=N, L=L, D=2 + 1 / Fields(a[0], r, N, L).e)


def l1_lead(fl, J, sigma):
    """the leading term of the l1 bound of Lemma 7 with the weight e^(sigma |mu|): alpha |c|^2 / r (without d0)"""
    L = fl.L; n = (np.abs(fl.c) * np.exp(sigma * np.abs(np.arange(-L, L + 1)))[None, :]).sum()
    return (1 / (2 * J + 3) + fl.e) * n ** 2 / fl.r


SIGMAS = [0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5]


def cmd_sigma(a, o):
    """rows: state, r, sigma, Op in H (full Lemma C with the strip), Op leading in H, Op leading in l1 (e^(sigma|mu|))"""
    s, J0, J = float(o.get("s", 2)), float(o.get("J0", 90)), int(o.get("J", 90)); rows = []
    for f in a:
        for r in [float(x) for x in o.get("r", "0.04,0.055").split(",")]:
            fl = Fields(f, r, 151); Dv = fl.D
            for sg in SIGMAS:
                b = bound_high(fl, J, s, J0, o.get("mutate"), sg); rows.append([os.path.basename(f), f"{Dv:.1f}", fl.L, r, sg, b["Op"], b["lead"], b["sup_term"], l1_lead(fl, J, sg)])
                print(rows[-1], flush=True)
    with open(o["out"], "w", newline="") as h:
        w = csv.writer(h); w.writerow(["state", "D", "L", "r", "sigma", "Op_H", "lead_H", "sup_term_H", "lead_l1"])
        w.writerows([[x if isinstance(x, str) else f"{x:.6g}" for x in row] for row in rows])


def z2_forecast(fl, s, J0, rad, kind="H", a_dag=1.0, mutate=None):
    """Z2 of Lemma 9 (A_all_box_second.md section 9) with the constants of the centre at j = 0: in H the multiplier norms M_s(f; 0), the shifts
    at the factor e^(s/J0), the norm |.|_* = K |.|_w (so rad is in |.|_*); in l1 the plain l1 norms. The smallest root of the majorant
    system and 2 (g(rad) - g(0))/(rad - rad/2)^2. Returns Z2 (inf when the majorant has no root)."""
    r, e, e1, w = fl.r, fl.e, fl.e1, fl.w; L = fl.L
    mn = (lambda F: mult_norm(F, s, J0, 0)) if kind == "H" else (lambda F: float(np.abs(F).sum()))
    ru = r * ((1 + 1 / J0) ** s if kind == "H" else 1.0); y0, c0, Z0, E0, P0 = mn(fl.Y), mn(fl.c), mn(fl.Z), mn(fl.E), mn(fl.P)
    a0 = float(((1 + e * (2 * np.arange(0, 3000) + 1)) / np.sqrt((2 * np.arange(0, 3000) + 1.0) ** 2 + w ** 2)).max()); wl = w * 0.999999
    def g(S):
        if S >= wl: return np.inf
        dE = 0.0
        for _ in range(4000):
            dZ = (1 / r) * ((c0 * np.exp(ru * dE / 2) * (y0 + S) - c0 * y0) / (1 - S / wl) + c0 * y0 * (S / wl) / (1 - S / wl))
            dP = y0 * S + S * S / 2 + e * ru * (Z0 * dZ + dZ * dZ / 2)
            new = dP + e1 * ru * (dE * (P0 + E0) + (E0 + dE) * (dP + dE))
            if abs(new - dE) < 1e-16 * max(1.0, abs(new)): dE = new; break
            if new > 1e6: return np.inf
            dE = new
        dZ = (1 / r) * ((c0 * np.exp(ru * dE / 2) * (y0 + S) - c0 * y0) / (1 - S / wl) + c0 * y0 * (S / wl) / (1 - S / wl))
        return a0 * c0 * np.exp(ru * dE / 2) * (Z0 + dZ) / (1 - S / wl)
    if rad == 0: return a_dag * (g(1e-4) + g(-1e-4) - 2 * g(0.0)) / 1e-8      # g''(0): the limit of the radius of the ball going to 0
    ra = rad / 2; g1 = (g(1e-6) - g(-1e-6)) / 2e-6
    return a_dag * 2 * (g(rad) - g(0.0) - g1 * rad) / (rad - ra) ** 2


def cmd_z2(a, o):
    s, J0 = float(o.get("s", 2)), float(o.get("J0", 90)); Kc = product_constant(s, J0, 200)[0]
    for f in a:
        for r in [float(x) for x in o.get("r", "0.04").split(",")]:
            fl = Fields(f, r, 151)
            for rad in (0, 1e-3, 1e-2, 3e-2):
                zh, zl = z2_forecast(fl, s, J0, rad), z2_forecast(fl, s, J0, rad, "l1")
                print(f"D {fl.D:.1f} r {r} radius {rad:g} (|.|_*): Z2/a_dag H {zh:.4g}  l1 {zl:.4g}; K {Kc:.1f}")


CASES = [(2.0, 90.0), (2.0, 1.0), (1.5, 90.0), (1.5, 1.0)]
HEAD = ["kind", "D", "r", "s", "J0", "sigma", "name", "value"]


def write_rows(path, rows):
    with open(path, "w", newline="") as h:
        w = csv.writer(h); w.writerow(HEAD); w.writerows([[x if isinstance(x, str) else f"{x:.6g}" for x in row] for row in rows])


def rows_far(a, o):
    """kind far: the measured norm of the far operator on the sections of the matrices K_D<D>_r<04|055>.npz of --npz, and Lemma C's bound,
    its sup term and the l1 bound of Lemma 7, for the four weights; kind K: the product constants"""
    import glob
    rows = []; J = int(o.get("J", 90))
    for f in sorted(glob.glob(os.path.join(o["npz"], "K_D*_r*.npz"))):
        z = np.load(f); r = float(z["r"]); D = float(z["D"]); st = [x for x in a if re.search(rf"_{int(round(D))}\.npz$", x)]; fl = Fields(st[0], r, 151) if st else None
        for s, J0 in CASES:
            for nq, nm, v in sections(z, s, J0, (60,), (2, 4, 7)): rows.append(["far", D, r, s, J0, 0, f"measured_{nq}p_{nm}h", v])
            if fl is not None:
                b = bound_high(fl, J, s, J0); rows += [["far", D, r, s, J0, 0, k, b[k]] for k in ("Op", "lead", "sup_term", "mc", "den")]
                rows.append(["far", D, r, s, J0, 0, "Op_l1", bound_high(fl, J, s, J0, kind="l1")["Op"]])
        rows.append(["far", D, r, 0.0, 1.0, 0, "measured_60p_7h_unweighted", sections(z, 0.0, 1.0, (60,), (7,))[0][2]])
        keys, Kc = with_negative(z["keys"], z["K"]); rows.append(["far", D, r, 0.0, 1.0, 0, "measured_l1_max_column", max(float(np.abs(c).sum()) for c in Kc)])
    for s, J0 in CASES:
        sh, pr, wn = product_constant(s, J0, 300); rows += [["K", 0, 0, s, J0, 0, "K_sharp", sh], ["K", 0, 0, s, J0, 0, "K_proved", pr], ["K", 0, 0, s, J0, 0, "w_inv_l2", wn]]
    for P in (6, 10, 14): rows.append(["K", 0, 0, 0.0, 1.0, 0, f"adversarial_ratio_unweighted_P{P}", adversarial_ratio(0.0, 1.0, P=P)])
    rows.append(["K", 0, 0, 2.0, 1.0, 0, "adversarial_ratio_P10", adversarial_ratio(2.0, 1.0)])
    return rows


def rows_lowest(a, o):
    """kind lowest: Lemma C's bound against D for the states a[] at J 90 and 120, in H (s 2, J0 90) and in l1, at r 0.04 and 0.046"""
    rows = []
    for f in a:
        for r in (0.04, 0.046):
            fl = Fields(f, r, 151)
            for J in (90, 120):
                rows.append(["lowest", fl.D, r, 2.0, 90.0, 0, f"Op_H_J{J}", bound_high(fl, J, 2.0, 90.0)["Op"]])
                rows.append(["lowest", fl.D, r, 2.0, 90.0, 0, f"Op_l1_J{J}", bound_high(fl, J, 2.0, 90.0, kind="l1")["Op"]])
            for sg in (0.0, 0.1, 0.2, 0.3):
                for nm, jh in (("near", 0),):
                    for kind, tag in (("H", "H"), ("l1", "l1")): rows.append(["sigma", fl.D, r, 2.0, 90.0, sg, f"Op_{nm}_{tag}", bound_high(fl, 90, 2.0, 90.0, sigma=sg, kind=kind, jh=jh)["Op"]])
    return rows


def rows_z2(a, o):
    rows = []; s, J0 = float(o.get("s", 2)), float(o.get("J0", 90))
    for f in a:
        for r in (0.04,):
            fl = Fields(f, r, 151)
            for s_, J0_ in ((2.0, 90.0), (3.0, 90.0), (2.0, 45.0)):
                Kc = product_constant(s_, J0_, 250)[0]
                for rad in (0, 1e-2):
                    zh = z2_forecast(fl, s_, J0_, rad); rows += [["z2", fl.D, r, s_, J0_, rad, "Z2_H", zh], ["z2", fl.D, r, s_, J0_, rad, "K_Z2_H", Kc * zh]]
            for rad in (0, 1e-2): rows.append(["z2", fl.D, r, 0.0, 1.0, rad, "Z2_l1", z2_forecast(fl, 2.0, 90.0, rad, "l1")])
    return rows


def cmd_table(a, o):
    """one CSV (--out), one number per row: far (measured, bound), K, lowest and sigma (Lemma C against D, r, J and the strip weight), z2, and
    block and next from --block=B_D100_r04.npz --state=STATE (when given)"""
    rows = rows_far(a, o) + rows_lowest(a, o) + rows_z2([x for x in a if re.search(r"(100|60)\.npz$", x)], o)
    if o.get("block"):
        z = np.load(o["block"]); D, r = float(z["D"]), float(z["r"])
        for s, J0 in CASES:
            out, nxt = block_report(z, o["state"], s, J0)
            rows += [["block", D, r, s, J0, 0, k, v] for k, v in out.items()]
            W = weights(int(z["N"]), int(z["L"]), s, J0); L = int(z["L"])
            for nu in sorted({x[1] for x in nxt}): rows.append(["next", D, r, s, J0, 0, f"colsum_AB_nu{nu}", max(x[3] for x in nxt if x[1] == nu)])
            rows.append(["next", D, r, s, J0, 0, "TBF_computed", float(np.sqrt(sum((x[3] / W[x[0], L + x[1]]) ** 2 for x in nxt)))])
    write_rows(o["out"], rows)
    for D, r in sorted({(x[1], x[2]) for x in rows if x[0] == "far" and x[6] == "Op"}):
        g = lambda n, s=2.0, J0=90.0: next(x[7] for x in rows if x[:3] == ["far", D, r] and x[3] == s and x[4] == J0 and x[6] == n)
        print(f"D {D:.0f} r {r}: measured {g('measured_60p_7h'):.4f}  bound {g('Op'):.4f}  sup term {g('sup_term'):.4f}  l1 bound {g('Op_l1'):.4f}")


def real_rows(F, mus):
    """the real coordinates (Re, Im of the harmonics mu > 0, odd) of an array F[p, mu + L] or of a stack of them, as one vector per array"""
    L = (F.shape[-1] - 1) // 2; G = F[..., L + np.array(mus)]
    return np.concatenate([G.real, G.imag], axis=-1).reshape(*F.shape[:-2], -1) if F.ndim > 2 else np.concatenate([G.real, G.imag], axis=-1).ravel()


def block_report(z, state, s, J0, dw=1e-4):
    """the block matrix I - P d Phi + omega column + pin row, in the real coordinates of the S-symmetric space, its inverse X' in l2, l1 and in
    the weighted l2 (conjugated by the weight, the omega coordinate weighted 1), the far part of the block columns (rows outside the block) and the
    columns next to the block through A_B"""
    keys = [tuple(k) for k in z["keys"]]; K = z["K"]; N, L, J, M, r = int(z["N"]), int(z["L"]), int(z["J"]), int(z["M"]), float(z["r"]); col = dict(zip(keys, K))
    mus = list(range(1, L + 1, 2)); nm = len(mus); S = lambda c: np.conj(c[:, ::-1])
    W = weights(N, L, s, J0); Wv = W[:, L + np.array(mus)]                                   # weights of the real rows, p x mu
    def vec(F): return np.concatenate([F[:, L + np.array(mus)].real.ravel(), F[:, L + np.array(mus)].imag.ravel()])
    wv = np.concatenate([Wv.ravel(), Wv.ravel()])                                          # one weight per real coordinate of an array
    inb = np.concatenate([np.fromfunction(lambda p, m: (p <= J) & (np.array(mus)[m.astype(int)] <= M), (N, nm)).ravel()] * 2).astype(bool)
    unk = [(p, mu, part) for p in range(J + 1) for mu in range(1, M + 1, 2) for part in (0, 1)]; n = len(unk)
    cols = np.empty((len(inb), n)); 
    for i, (p, mu, part) in enumerate(unk):
        c = col[(p, mu)]; cols[:, i] = vec(c + S(c) if part == 0 else 1j * (c - S(c)))
    ib = np.nonzero(inb)[0]; pos = {u: i for i, u in enumerate(unk)}
    # block rows in the order of unk: row index of (p, mu, part)
    rowof = np.array([(p * nm + mus.index(mu)) + part * N * nm for p, mu, part in unk]); KBB = cols[rowof]
    # omega column: -d Phi / d omega at fixed Y, by the central difference
    fl = Fields(state, r, N, L); b1 = ls.Basis(fl.e, fl.w + dw, N, fl.L, r=r); b2 = ls.Basis(fl.e, fl.w - dw, N, fl.L, r=r)
    dPhi_w = (ls.phi(b1, fl.Y)[0] - ls.phi(b2, fl.Y)[0]) / (2 * dw); cw = vec(dPhi_w)
    Mx = np.zeros((n + 1, n + 1)); Mx[:n, :n] = np.eye(n) - KBB; Mx[:n, n] = -cw[rowof]; pin = unk.index((0, 1, 0)); Mx[n, pin] = 1.0
    Xi = np.linalg.inv(Mx); sv = np.linalg.svd(Mx, compute_uv=False)
    wB = np.concatenate([wv[rowof], [1.0]]); Mw = Mx * wB[:, None] / wB[None, :]; svw = np.linalg.svd(Mw, compute_uv=False)
    out = dict(n=n + 1, sigmin_l2=sv[-1], inv_l2=1 / sv[-1], inv_l1=np.abs(Xi).sum(0).max(), inv_w=1 / svw[-1], sigmin_w=svw[-1], cond_l2=sv[0] / sv[-1], cond_w=svw[0] / svw[-1])
    # far part of the block columns: rows outside the block
    far = cols.copy(); far[rowof] = 0; fw_ = far * wv[:, None] / wB[None, :n]
    out["TFB_l1"] = np.abs(far).sum(0).max(); out["TFB_w"] = np.linalg.svd(fw_, compute_uv=False)[0]; out["TFB_w_col"] = np.sqrt((fw_ ** 2).sum(0)).max()
    out["cw_l1"] = np.abs(cw[rowof]).sum() + np.abs(cw[~inb]).sum(); out["cw_w"] = float(np.sqrt(((cw * wv) ** 2).sum()))
    # columns next to the block: unknowns (q, nu) with q = J + 1 or nu > M; their block rows through A_B
    nxt = []
    for (q, nu), c in zip(keys, K):
        if q <= J and nu <= M: continue
        for part in (0, 1):
            h = vec(c + S(c) if part == 0 else 1j * (c - S(c))); g = np.concatenate([h[rowof], [0.0]]); x = Xi @ g
            nxt.append((q, nu, part, np.abs(x).sum(), np.abs(h[rowof]).sum(), float(np.sqrt(((h * wv) ** 2).sum()))))
    return out, nxt


def cmd_blockrep(a, o):
    z = np.load(a[0]); rows = []; D = float(z["D"]); r = float(z["r"])
    for s, J0 in CASES:
        out, nxt = block_report(z, o["state"], s, J0)
        for k, v in out.items(): rows.append(["block", D, r, s, J0, 0, k, v])
        nu_ = sorted({x[1] for x in nxt})
        for nu in nu_:
            sub = [x for x in nxt if x[1] == nu]; w_ = weights(int(z["N"]), int(z["L"]), s, J0)
            rows.append(["next", D, r, s, J0, 0, f"colsum_AB_nu{nu}", max(x[3] for x in sub)])
        b = np.sqrt(sum((x[3] / weights(int(z["N"]), int(z["L"]), s, J0)[x[0], int(z["L"]) + x[1]]) ** 2 for x in nxt)); rows.append(["next", D, r, s, J0, 0, "TBF_computed", b])
        print(f"s {s} J0 {J0}: sigmin l2 {out['sigmin_l2']:.3e}, inverse l2 {out['inv_l2']:.3e} l1 {out['inv_l1']:.3e} weighted {out['inv_w']:.3e}; far part of block columns l1 {out['TFB_l1']:.3g} weighted-l2 {out['TFB_w']:.3g}", flush=True)
    with open(o["out"], "w", newline="") as h:
        w = csv.writer(h); w.writerow(HEAD); w.writerows([[x if isinstance(x, str) else f"{x:.6g}" for x in row] for row in rows])


def dense_multiplier_norm(f, s, J0, j, P=40, Lh=14):
    """the largest singular value of W C_f W^-1 on the section p in [j, j + P), |mu| <= Lh (the true norm of the multiplier on it)"""
    Lf = (f.shape[1] - 1) // 2; idx = [(p, m) for p in range(j, j + P) for m in range(-Lh, Lh + 1)]; n = len(idx); pos = {ix: i for i, ix in enumerate(idx)}
    M = np.zeros((n, n), complex)
    for (p, m), i in pos.items():
        for (q, k), jx in pos.items():
            dp, dm = p - q, m - k
            if dp >= 0 and abs(dm) <= Lf and dp < f.shape[0]: M[i, jx] = f[dp, dm + Lf]
    w = np.array([(1 + (p + abs(m)) / J0) ** s for p, m in idx]); return float(np.linalg.svd(M * w[:, None] / w[None, :], compute_uv=False)[0])


def product_ratio(f, g, s, J0):
    from scipy.signal import fftconvolve
    P, M = f.shape[0] + g.shape[0], (f.shape[1] - 1) // 2 + (g.shape[1] - 1) // 2
    fg = fftconvolve(f, g)[:P, :]; wl = lambda F: weights(F.shape[0], (F.shape[1] - 1) // 2, s, J0)
    nw = lambda F: float(np.sqrt((np.abs(F * wl(F)) ** 2).sum())); return nw(fg) / (nw(f) * nw(g))


def adversarial_ratio(s, J0, P=10, Mh=12, its=6, seed=0):
    """alternating singular vectors: the largest |fg|_w / (|f|_w |g|_w) found on a section of P powers and |mu| <= Mh (a lower bound of the best constant)"""
    from scipy.signal import fftconvolve
    rng = np.random.default_rng(seed); p = np.arange(P)[:, None]; mu = np.arange(-Mh, Mh + 1)[None, :]; w = (1 + (p + np.abs(mu)) / J0) ** s
    Pout, Mout = 2 * P - 1, 2 * Mh; wo = (1 + (np.arange(Pout)[:, None] + np.abs(np.arange(-Mout, Mout + 1))[None, :]) / J0) ** s

    def opmat(g):
        cols = []
        for i in range(P):
            for j in range(-Mh, Mh + 1):
                e = np.zeros((P, 2 * Mh + 1), complex); e[i, j + Mh] = 1 / w[i, j + Mh]; cols.append((fftconvolve(g, e) * wo).ravel())
        return np.array(cols).T
    g = rng.normal(size=(P, 2 * Mh + 1)) * np.exp(-0.2 * (p + np.abs(mu))) + 0j; g = g / np.sqrt((np.abs(g * w) ** 2).sum()); best = 0.0
    for it in range(its):
        u, sv, vh = np.linalg.svd(opmat(g), full_matrices=False); best = float(sv[0])
        f = vh[0].conj().reshape(P, 2 * Mh + 1) / w; g = f / np.sqrt((np.abs(f * w) ** 2).sum())
    return best


def feasible(a, b, c, d, mutate=None):
    """Lemma E: a lam with a + b/lam < 1 and lam c + d < 1 exists iff a, d < 1 and b c < (1 - a)(1 - d)"""
    return a < 1 and d < 1 and ((b + c) < (1 - a) * (1 - d) if mutate == "coupling" else b * c < (1 - a) * (1 - d))


def lam_exists(a, b, c, d):
    if a >= 1 or d >= 1: return False
    lo, hi = b / (1 - a), (1 - d) / c if c > 0 else np.inf; return lo < hi


def cmd_check(a, o):
    mutate = o.get("mutate"); ok = True; rng = np.random.default_rng(1); st = o.get("state", os.path.expanduser("~/outhardy/states/u_13_90_100.npz")); say = lambda ok_, m: print(("ok   " if ok_ else "FAIL ") + m, flush=True)
    # 1. K h against the central difference of Phi (low_symbol.py's control)
    r1 = ls.fd_check(mutate if mutate in ("e", "abs", "denominator") else None, st); say(r1, "d Phi h against the central difference of Phi (1e-5)"); ok &= r1
    # 2. the product constant (Lemma A): the weighted ratio of random and of box-shaped arrays is below K
    s, J0 = 2.0, 1.0; sharp, proved, _ = product_constant(s, J0, 200); worst = 0.0
    ss = 0.0 if mutate == "weight" else s
    for t in range(40):
        f = rng.normal(size=(12, 25)) * (rng.random((12, 25)) < 0.5) + 0j; g = rng.normal(size=(12, 25)) * (rng.random((12, 25)) < 0.5) + 0j; worst = max(worst, product_ratio(f, g, ss, J0))
    box = np.ones((30, 61), complex); worst = max(worst, product_ratio(box, box, ss, J0)); adv = adversarial_ratio(ss, J0); worst = max(worst, adv)
    r2 = worst <= sharp and adv >= 0.6 * sharp * (0 if mutate == "weight" else 1)
    say(r2, f"|fg|_w / (|f|_w |g|_w): random, box and alternating-singular-vector arrays reach {worst:.3f} (adversarial {adv:.3f}); K sharp {sharp:.3f}, K proved {proved:.3f} (s {ss}, J0 {J0})"); ok &= r2
    # 3. the multiplier lemma (Lemma B) in a stress case where the commutator matters: s 3, J0 1, j 10, c cut to p < 12 and |mu| <= 8
    fl = Fields(st, 0.04, 151); c = fl.c.copy(); L = fl.L; c[12:] = 0; c[:, L + 9:] = 0; c[:, :L - 8] = 0; ms, mJ, mj = 3.0, 1.0, 10
    meas = dense_multiplier_norm(c, ms, mJ, mj); bnd = mult_norm(c, ms, mJ, mj, mutate if mutate in ("commutator", "sup") else None); T = sup_torus(c)[0]
    r3 = meas <= bnd and meas >= T * (1 - 1e-3); say(r3, f"multiplier: measured {meas:.4f}, bound {bnd:.4f}, T {T:.4f}, the bound without the commutator {mult_norm(c, ms, mJ, mj, 'commutator'):.4f}"); ok &= r3
    # 4. Lemma C against the far operator on a section (D 100, J 90): measured at most the bound, and the bound not vacuous
    z = {}; cols = {}
    for q in range(92, 112):
        for nu in (1, 3): cols[(q, nu)] = fl.far.K(fl.far.unit(q, nu))
    keys = sorted(cols); z = dict(keys=np.array(keys), K=np.array([cols[k] for k in keys]), N=151, L=fl.L, J=90)
    meas = sections(z, 2.0, 90.0, (20,), (2,))[0][2]; b = bound_high(fl, 90, 2.0, 90.0, mutate if mutate in ("diag", "sup", "commutator", "nodc") else None)["Op"]
    r4 = meas <= b <= 3 * meas; say(r4, f"far operator: measured {meas:.4f} (20 powers, 2 harmonics), Lemma C bound {b:.4f} (D {fl.D:.0f}, J 90, s 2, J0 90)"); ok &= r4
    # 5. Lemma E: the criterion against the existence of lam, 2000 random 2 x 2 matrices of norms
    bad = 0
    for t in range(2000):
        a_, d_ = rng.random(2) * 1.2; b_, c_ = rng.random(2) * 0.8
        if feasible(a_, b_, c_, d_, mutate) != lam_exists(a_, b_, c_, d_): bad += 1
    r5 = bad == 0; say(r5, f"coupling criterion b c < (1 - a)(1 - d) against the existence of lam: {bad} of 2000 differ"); ok &= r5
    return 0 if ok else 1


def cmd_block(a, o):
    """columns of d Phi at the block unknowns (p <= J, odd mu = 1..M) and at the next harmonics (p <= J + 1, mu = M + 2 .. M + dm),
    on N powers and harmonics |mu| <= L; the harmonics -mu follow by the symmetry S"""
    from multiprocessing import Pool
    r, J, M, N, dm = float(o.get("r", 0.04)), int(o.get("J", 90)), int(o.get("M", 13)), int(o.get("N", 151)), int(o.get("dm", 14)); L = M + dm
    jobs = [(a[0], r, N, L, q, nu) for q in range(0, J + 2) for nu in range(1, M + dm + 1, 2)]
    t0 = time.time(); cols = {}
    with Pool(int(o.get("procs", 3))) as pool:
        for i, (q, nu, k) in enumerate(pool.imap_unordered(column, jobs, chunksize=4)):
            cols[(q, nu)] = k.astype(np.complex64) if o.get("single") else k
            if i % 100 == 0: print(f"[{time.time() - t0:5.0f} s] {i}/{len(jobs)}", flush=True)
    keys = sorted(cols); np.savez(o["out"], keys=np.array(keys), K=np.array([cols[k] for k in keys]), r=r, J=J, M=M, N=N, L=L, D=2 + 1 / Fields(a[0], r, N, L).e)


def with_negative(keys, Kc):
    """add the columns of the harmonics -nu by the symmetry S: (S f)(p, mu) = conj f(p, -mu), K S = S K for the real centre"""
    kk = [tuple(k) for k in keys]; K2 = list(Kc); k2 = list(kk)
    for (q, nu), c in zip(kk, Kc): k2.append((q, -nu)); K2.append(np.conj(c[:, ::-1]))
    return k2, np.array(K2)


def sections(z, s, J0, nqs, nms):
    keys, Kc = with_negative(z["keys"], z["K"]); N, L = int(z["N"]), int(z["L"]); W = weights(N, L, s, J0); out = []
    for nq in nqs:
        for nm in nms:
            sel = [i for i, (q, nu) in enumerate(keys) if q < int(z["J"]) + 2 + nq and abs(nu) < 2 * nm]
            M = np.stack([(Kc[i] * W).ravel() / W[keys[i][0], L + keys[i][1]] for i in sel], axis=1)
            out.append((nq, nm, float(np.linalg.svd(M, compute_uv=False)[0])))
    return out


def cmd_norm(a, o):
    z = np.load(a[0]); s, J0 = float(o.get("s", 2)), float(o.get("J0", 90))
    for nq, nm, v in sections(z, s, J0, (10, 20, 40, 60), (2, 4, 7)): print(f"D {float(z['D']):.1f} s {s} J0 {J0}: {nq} powers, {nm} odd harmonics: norm {v:.4f}")


def main(argv):
    o = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "") for a in argv if a.startswith("--")); pos = [a for a in argv if not a.startswith("--")]
    cmds = dict(bound=cmd_bound, matrix=cmd_matrix, norm=cmd_norm, block=cmd_block, sigma=cmd_sigma, z2=cmd_z2, table=cmd_table, blockrep=cmd_blockrep)
    if pos and pos[0] == "check": return cmd_check(pos[1:], o)
    if pos and pos[0] in cmds: cmds[pos[0]](pos[1:], o); return 0
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
