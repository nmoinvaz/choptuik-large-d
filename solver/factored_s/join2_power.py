"""Where the n^-3 of the two-series join comes from (#1128, notes/FACTORED_FORM_S.md section 14).

join2_power.csv has the columns kind, id, D, value (D is a label where it is not a number). Each stage rewrites its own kinds and keeps
the others. Stages, in the order they are run (JAC is the dump's folder, a raw output):

  dump   : J and the band's part Jb of join2_mp's M = 3 join (a = 0) at each stored solution (a json of join2_band.py's sweep or fine
           scan) at x_l = 1/sqrt 2 (E = 1); one json per D.            --out=JAC [--procs=4] FILE.json ...
  schur  : the 4 x 4 Schur complement S of the hp-scaled J on fixed harmonic test vectors (14.2).      --jac=JAC --csv=
           kinds S (id "row|column"), sigmaJ, sigmaS (id 1..4, the least first), sigmaLL, detcheck
  zeros  : the zeros in k of det L_k, L_k = omega D_o + diag(k alpha_i - beta_i) (14.3).   --jac=JAC --csv=      kind zero
  fit    : the phase row's powers, the pole test and the residue exponents of the U rows, the singular values' scalings, the assembled
           S against sigma_min (14.2, 14.4).   --csv=      kinds pfit_phase, pole_fit, assemble, pole_test, pole_exp, sv_scaling
  phase  : the local frequency of ln sigma_min n^3 in three windows against pi - 2 Im k_+/n (14.3).     --csv=     kinds nu_fit, nu_der
  band   : the singular values of the band's U block and the overlap of its first left vector with L_k0's null vector (14.2).
           --jac=JAC --csv=         kinds bandU, bandU_pfit, bandU_nu
  sym    : sympy checks of det L_k's zeros at constant alpha, beta, of D_o and of the block determinant.
  homotopy : F(z) = (1 - s) F(z0) of the M = 5 join by pseudo-arclength in (y, s), y hp's scaled unknowns, from the stored M = 3
           solution embedded at M = 5; each turning point of s is recorded (a cubic Hermite estimate of its s, sigma_min of R J C and
           the null vector).   --M=5 --from=M3SOLUTION.json --out=PREFIX [--D=] [--xl=0.7] [--K=300] [--h0=1e-2] [--resume=CKPT]
  jy     : sigma(R J C) and the null vector at the point of a checkpoint.     --D= --ckpt= --out=
  newton : Newton on F = 0 from the point of a checkpoint (exit 0 only at max|F| <= 1e-60).     --D= --ckpt= [--its=14]
  --selftest [--mutate=rows|scale_power|planted_power|pole_sign|kappa_sign|fold]: exit 0; each mutation exits 1.
  Mutations of the stages: fit --mutate=pole_shift, phase --mutate=kappa_sign, band --mutate=band_vec|kappa_sign, sym --mutate=sym_wrong.
"""
import concurrent.futures as cf
import csv
import glob
import json
import math
import os
import sys
import tempfile
import time

import gmpy2
import mpmath as mp
import numpy as np
from gmpy2 import mpfr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

XL_E1 = "0.7071067811865475244"
DIGITS = 70


def opts(argv):
    o, pos = {}, []
    for a in argv:
        if a.startswith("--"):
            k, eq, v = a[2:].partition("=")
            o[k] = v if eq else "1"
        else:
            pos.append(a)
    return o, pos


def _dump_one(args):
    """J and Jb (raw, 3M + 1 square) at the stored solution of one json, x_l as given; returns the output path"""
    f, out, xl = args
    import join2_band as jb
    import join2_mp as jm
    d = json.load(open(f))
    jm.setprec(int(d.get("bits", 420)))
    M, D = d["M"], d["D"]
    name = "%s/D%g_M%d.json" % (out, D, M)
    if os.path.exists(name):
        return name
    t0 = time.time()
    z = np.array([mpfr(x) for x in d["z"]], dtype=object)
    Jn = jm.Join(D, M, xl=xl, ks=d["ks"], K=d["K"], a=0)
    F, J, Jb, J1, bval, b1val, N = jb.evaluate(Jn, z)
    fmt = lambda A: [[mp.nstr(jm.to_mp(x), DIGITS) for x in row] for row in A]
    rec = dict(D=D, n=D - 2, M=M, xl=xl, ks=d["ks"], K=d["K"], N=N, F=float(jm.maxabs(F)), src=os.path.basename(f),
               z=d["z"], J=fmt(J), Jb=fmt(Jb), J1=fmt(J1), seconds=time.time() - t0)
    json.dump(rec, open(name + ".tmp", "w"))
    os.replace(name + ".tmp", name)
    print("D %g: F %.2e  %.0f s" % (D, rec["F"], rec["seconds"]), flush=True)
    return name


def dump(o, files):
    os.makedirs(o["out"], exist_ok=True)
    xl = o.get("xl", XL_E1)
    jobs = [(f, o["out"], xl) for f in files]
    procs = int(o.get("procs", 1))
    if procs <= 1:
        for j in jobs:
            _dump_one(j)
    else:
        with cf.ProcessPoolExecutor(procs, mp_context=__import__("multiprocessing").get_context("spawn")) as ex:
            list(ex.map(_dump_one, jobs))


# ---------------------------------------------------------------- the harmonic basis and the Schur complement

# unknown order of join2_mp's z: p1 (3), c0 (3), m_h (3), Delta; row order p (3), m (3), c (3), phase. Harmonic bases of the M = 3
# half grid theta_i = i pi/3: odd fields cos t, sin t, cos 3t (the Nyquist), even fields 1, cos 2t, sin 2t; orthonormal on the grid.
SMALL_ROWS = [0, 1, 2, 9]              # U = (p + m)/sqrt 2 in harmonics (c1, s1, c3), then the phase row
LARGE_ROWS = [3, 4, 5, 6, 7, 8]        # W = (p - m)/sqrt 2 (3), c (3)
SMALL_COLS = [0, 1, 2, 3]              # c0 harmonics (1, cos 2, sin 2), Delta
LARGE_COLS = [4, 5, 6, 7, 8, 9]        # p1 (3), m_h (3)
ROW_NAMES = ["U_c1", "U_s1", "U_c3", "phase"]
COL_NAMES = ["c0_1", "c0_c2", "c0_s2", "Delta"]


def harmonic_bases():
    th = [i * mp.pi / 3 for i in range(3)]
    Bo = mp.matrix([[mp.cos(t), mp.sin(t), mp.cos(3 * t)] for t in th])
    Be = mp.matrix([[1, mp.cos(2 * t), mp.sin(2 * t)] for t in th])
    for B in (Bo, Be):
        for j in range(3):
            nr = mp.sqrt(sum(B[i, j] ** 2 for i in range(3)))
            for i in range(3):
                B[i, j] /= nr
    return Bo, Be


def scaled_J(rec, mut=""):
    """hp-scaled J of a dump record as an mpmath matrix (the same rule as join2_mp.scale_vectors); the mutation scales the c rows by
    one more power sqrt n"""
    n = mp.mpf(rec["n"])
    sn = mp.sqrt(n)
    R = [sn] * 6 + [n * (sn if mut == "scale_power" else 1)] * 3 + [mp.mpf(1)]
    C = [1 / sn] * 3 + [1 / n] * 3 + [1 / sn] * 3 + [mp.mpf(1)]
    return mp.matrix([[R[i] * mp.mpf(rec["J"][i][j]) * C[j] for j in range(10)] for i in range(10)])


def to_harmonic(Js):
    """Y Js W with Y the rows (U, W, c, phase) in harmonics and W the columns (c0, Delta, p1, m_h) in harmonics: orthogonal maps, so the
    singular values are Js's"""
    Bo, Be = harmonic_bases()
    r2 = mp.sqrt(2)
    Y = mp.zeros(10, 10)
    W = mp.zeros(10, 10)
    for i in range(3):
        for j in range(3):
            Y[i, j] = Y[i, 3 + j] = Bo[j, i] / r2
            Y[3 + i, j] = Bo[j, i] / r2
            Y[3 + i, 3 + j] = -Bo[j, i] / r2
            Y[6 + i, 6 + j] = Be[j, i]
            W[3 + j, i] = Be[j, i]
            W[j, 4 + i] = Bo[j, i]
            W[6 + j, 7 + i] = Bo[j, i]
    Y[9, 9] = 1
    W[9, 3] = 1
    return Y * Js * W


def schur(Jh, mut=""):
    """S = J_ss - J_sl J_ll^-1 J_ls on the fixed index sets above; returns S (4 x 4), J_ll's extreme singular values and the
    determinant check det Jh / (det J_ll det S) up to the permutation's sign. The mutation moves the phase row to the large rows."""
    rs = [0, 1, 2, 3] if mut == "rows" else SMALL_ROWS
    rl = [4, 5, 6, 7, 8, 9] if mut == "rows" else LARGE_ROWS
    sub = lambda r, c: mp.matrix([[Jh[i, j] for j in c] for i in r])
    A, B, C, Dd = sub(rs, SMALL_COLS), sub(rs, LARGE_COLS), sub(rl, SMALL_COLS), sub(rl, LARGE_COLS)
    S = A - B * mp.inverse(Dd) * C
    sv = mp.svd_r(Dd, compute_uv=False)
    return S, (sv[0], sv[5]), mp.det(Dd) * mp.det(S)


def load_dumps(d):
    recs = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(d, "D*_M3.json")))]
    return sorted(recs, key=lambda r: r["D"])


def schur_stage(o):
    mp.mp.dps = 50
    rows = []
    for rec in load_dumps(o["jac"]):
        Js = scaled_J(rec)
        Jh = to_harmonic(Js)
        S, (dmax, dmin), prod = schur(Jh, o.get("mutate", ""))
        sJ = mp.svd_r(Js, compute_uv=False)
        sS = mp.svd_r(S, compute_uv=False)
        detJ = mp.det(Jh)
        # row/column permutations of (small, large) change the sign only
        chk = abs(abs(detJ) / abs(prod) - 1)
        rec["S"] = S
        for a in range(4):
            for b in range(4):
                rows.append(("S", "%s|%s" % (ROW_NAMES[a], COL_NAMES[b]), rec["D"], mp.nstr(S[a, b], 15)))
        for k in range(4):
            rows.append(("sigmaJ", str(k + 1), rec["D"], mp.nstr(sJ[9 - k], 15)))
            rows.append(("sigmaS", str(k + 1), rec["D"], mp.nstr(sS[3 - k], 15)))
        rows.append(("sigmaLL", "max", rec["D"], mp.nstr(dmax, 10)))
        rows.append(("sigmaLL", "min", rec["D"], mp.nstr(dmin, 10)))
        rows.append(("detcheck", "", rec["D"], mp.nstr(chk, 5)))
        print("D %g: sigma_min J %s S %s  J_ll [%s, %s]  det check %s" % (
            rec["D"], mp.nstr(sJ[9], 6), mp.nstr(sS[3], 6), mp.nstr(dmin, 4), mp.nstr(dmax, 4), mp.nstr(chk, 3)), flush=True)
    write_csv(o["csv"], "S,sigmaJ,sigmaS,sigmaLL,detcheck", rows)


CSV_HEAD = ["kind", "id", "D", "value"]


def write_csv(path, replace_kinds, rows):
    """rewrite the rows of the given kinds (a string of kind names separated by commas), keeping the others"""
    kinds = set(replace_kinds.split(","))
    old = []
    if os.path.exists(path):
        old = [r for r in csv.reader(open(path)) if r and r[0] != "kind" and r[0] not in kinds]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(CSV_HEAD)
        w.writerows(old)
        w.writerows(rows)


# ---------------------------------------------------------------- the zeros of det L_k

def horizon_zeros(rec):
    """The zeros in k of det L_k, L_k = omega D_o + diag(k alpha_i - beta_i), at a stored solution (a = 0 horizon series: c_1 = -G_0/2, so
    alpha_i = 1 - G_0,i and beta_i = G_0,i + N - 1, with G_0 = -(n - 1) X_0/(1 + X_0) and (omega D_e - (n - 1) - diag q_0) X_0 = q_0,
    q_0 = 2 m_h^2). Returns (omega, G_0, k_real, k_plus) with k_plus the zero of positive imaginary part."""
    import gmpy2
    import join2_mp as jm
    mp.mp.dps = 50
    n = mp.mpf(rec["n"])
    z = [mp.mpf(x) for x in rec["z"]]
    mh, Dl = z[6:9], z[9]
    om = 2 * mp.pi / Dl
    Do = mp.matrix([[mp.mpf(str(x)) for x in row] for row in jm.dmat(3, True)])
    De = mp.matrix([[mp.mpf(str(x)) for x in row] for row in jm.dmat(3, False)])
    q0 = [2 * m * m for m in mh]
    Mx = om * De - (n - 1) * mp.eye(3)
    for i in range(3):
        Mx[i, i] -= q0[i]
    X0 = mp.lu_solve(Mx, mp.matrix(q0))
    G0 = [-(n - 1) * X0[i] / (1 + X0[i]) for i in range(3)]
    al = [1 - g for g in G0]
    be = [g + n / 2 - 1 for g in G0]
    ks = [mp.mpf(j) for j in range(4)]
    dets = [mp.det(om * Do + mp.diag([k * al[i] - be[i] for i in range(3)])) for k in ks]
    # cubic through four points, exact
    coef = mp.lu_solve(mp.matrix([[k ** j for j in (3, 2, 1, 0)] for k in ks]), mp.matrix(dets))
    roots = mp.polyroots([coef[i] for i in range(4)], maxsteps=200, extraprec=100)
    kr = [r for r in roots if abs(mp.im(r)) < mp.mpf("1e-20")][0]
    kp = [r for r in roots if mp.im(r) > mp.mpf("1e-20")][0]
    return om, G0, mp.re(kr), kp


def zeros_stage(o):
    rows = []
    for rec in load_dumps(o["jac"]):
        om, G0, kr, kp = horizon_zeros(rec)
        rows += [("zero", "omega", rec["D"], mp.nstr(om, 15)), ("zero", "k_real", rec["D"], mp.nstr(kr, 15)),
                 ("zero", "k_plus_re", rec["D"], mp.nstr(mp.re(kp), 15)), ("zero", "k_plus_im", rec["D"], mp.nstr(mp.im(kp), 15))]
        rows += [("zero", "G0_%d" % i, rec["D"], mp.nstr(G0[i], 15)) for i in range(3)]
        print("D %g: k_real - N %s  k_plus - N %s + %s i  omega %s" % (rec["D"], mp.nstr(kr - rec["n"] / 2, 8), mp.nstr(mp.re(kp) - rec["n"] / 2, 8), mp.nstr(mp.im(kp), 6), mp.nstr(om, 6)), flush=True)
    write_csv(o["csv"], "zero", rows)


# ---------------------------------------------------------------- the fits of S(n) (section 14.2, 14.4)

def read_rows(path):
    """{kind: {id: {D: float}}} of the CSV (D as float where it parses)"""
    out = {}
    for r in csv.DictReader(open(path)):
        try:
            d = float(r["D"])
        except ValueError:
            d = r["D"]
        out.setdefault(r["kind"], {}).setdefault(r["id"], {})[d] = float(r["value"]) if r["value"] not in ("",) else float("nan")
    return out


def lstsq(A, y):
    sys.path.insert(0, os.path.join(HERE, "..", "proof"))
    import la
    return np.asarray(la.lstsq(A, y)[0], float)


def pole_fit(n, y, k0, a_grid, b_grid, mut=""):
    """y = rho n^a / sin(pi k0) + tau n^b, weights 1/|y|; (a, b) on the grids, (rho, tau) by la.lstsq: returns (rel rms, a, b, rho, tau)"""
    sn = np.sin(np.pi * (-k0 if mut == "pole_sign" else k0))
    w = 1 / np.abs(y)
    best = None
    for a in a_grid:
        c1 = n ** a / sn
        for b in b_grid:
            A = np.column_stack([c1, n ** b]) * w[:, None]
            c = lstsq(A, y * w)
            rel = float(np.sqrt(np.mean((A @ c - y * w) ** 2)))
            if best is None or rel < best[0]:
                best = (rel, float(a), float(b), float(c[0]), float(c[1]))
    return best


def power_fit(n, y, mut=""):
    """ln |y| = ln g + p ln n + b / n by la.lstsq (y of one sign): returns (p, b, rms of ln)"""
    A = np.column_stack([np.ones(len(n)), np.log(n), 1 / n])
    c = lstsq(A, np.log(np.abs(y)))
    return float(c[1] * (-1 if mut == "power_sign" else 1)), float(c[2]), float(np.sqrt(np.mean((A @ c - np.log(np.abs(y))) ** 2))), float(c[0])


ROWS_U = ["U_c1", "U_s1", "U_c3"]
ENT_U = ["%s|%s" % (r, c) for r in ROWS_U for c in COL_NAMES]
ENT_P = ["phase|%s" % c for c in COL_NAMES]


def model_S(n, k0, par):
    """the 4 x 4 S at (n, k0) from fitted parameters par[entry] = (a, b, rho, tau) for the U rows and (p, g) for the phase row"""
    S = np.zeros((4, 4))
    sn = np.sin(np.pi * k0)
    for i, r in enumerate(ROWS_U):
        for j, c in enumerate(COL_NAMES):
            a, b, rho, tau = par["%s|%s" % (r, c)]
            S[i, j] = rho * n ** a / sn + tau * n ** b
    for j, c in enumerate(COL_NAMES):
        p, g = par["phase|%s" % c]
        S[3, j] = g * n ** p
    return S


def fit_stage(o):
    t = read_rows(o["csv"])
    Ds = np.array(sorted(t["sigmaJ"]["1"]))
    n = Ds - 2
    k0 = np.array([t["zero"]["k_real"][d] for d in Ds])
    Sv = {e: np.array([t["S"][e][d] for d in Ds]) for e in ENT_U + ENT_P}
    mut = o.get("mutate", "")
    rows = []
    # (1) the phase row: power law over D >= lo, spread over lo
    par = {}
    for e in ENT_P:
        for lo in (120, 200, 300):
            sel = Ds >= lo
            p, b, rms, lng = power_fit(n[sel], Sv[e][sel], mut)
            rows.append(("pfit_phase", e, "D>=%d" % lo, "%.4f" % p))
            rows.append(("pfit_phase_rms", e, "D>=%d" % lo, "%.4g" % rms))
            if lo == 200:
                par[e] = (p, float(np.exp(lng)) * float(np.sign(Sv[e][sel][0])))
        loc = [(Ds[i], np.log(abs(Sv[e][i + 1] / Sv[e][i])) / np.log(n[i + 1] / n[i])) for i in range(len(Ds) - 1) if Ds[i] in (120, 200, 300, 500.4, 700) and Ds[i + 1] in (200, 202, 300, 500.4, 700, 1000)]
    # (2) the U rows: pole + regular, over training ranges
    ag, bg = np.arange(-6.0, -3.49, 0.05), np.arange(-4.5, -1.49, 0.1)
    par80 = {}
    for lo, hi, tag in ((50, 204.1, "train"), (80, 1001, "all80"), (50, 1001, "all50"), (120, 1001, "all120")):
        sel = (Ds >= lo) & (Ds <= hi)
        for e in ENT_U:
            rel, a, b, rho, tau = pole_fit(n[sel], Sv[e][sel], k0[sel], ag, bg, mut)
            rows += [("pole_fit", e + "|a", tag, "%.3f" % a), ("pole_fit", e + "|b", tag, "%.3f" % b), ("pole_fit", e + "|rho", tag, "%.5g" % rho),
                     ("pole_fit", e + "|tau", tag, "%.5g" % tau), ("pole_fit", e + "|rel_rms", tag, "%.4f" % rel)]
            if tag == "train":
                par[e] = (a, b, rho, tau)
            if tag == "all80":
                par80[e] = (a, b, rho, tau)
    # (3) the assembled S against the measured sigma_min of S
    for d in (30, 50, 80, 120, 200, 300, 500.4, 700, 1000):
        if d not in Ds:
            continue
        i = list(Ds).index(d)
        Sm = model_S(n[i], k0[i], {**par, **{e: (par[e][0], par[e][1]) for e in ENT_P}})
        sm = np.linalg.svd(Sm, compute_uv=False)
        sd = np.linalg.svd(np.array([[Sv[r + "|" + c][i] if r != "phase" else Sv["phase|" + c][i] for c in COL_NAMES] for r in ROWS_U + ["phase"]]), compute_uv=False)
        sm80 = np.linalg.svd(model_S(n[i], k0[i], {**par80, **{e: (par[e][0], par[e][1]) for e in ENT_P}}), compute_uv=False)
        rows += [("assemble", "sigma_min_model", d, "%.5g" % sm[3]), ("assemble", "sigma_min_S", d, "%.5g" % sd[3]),
                 ("assemble", "ratio", d, "%.4f" % (sm[3] / sd[3])), ("assemble", "ratio_fit_D80_to_1000", d, "%.4f" % (sm80[3] / sd[3]))]
        print("D %g: sigma_min model %.4g  measured (S) %.4g  ratio %.3f" % (d, sm[3], sd[3], sm[3] / sd[3]))
    # (4) the pole test: S sin(pi k0) is smooth where S oscillates (the mutation shifts k0 by 1/2)
    kk = k0 + (0.5 if mut == "pole_shift" else 0.0)
    bad = 0
    for e in ("U_c3|Delta", "U_s1|Delta", "U_c1|Delta", "U_c3|c0_c2", "U_s1|c0_c2", "U_c1|c0_c2"):
        sel = (Ds >= 88) & (Ds <= 98.5)
        raw = np.abs(Sv[e][sel] * n[sel] ** 4.5)
        res = np.abs(Sv[e][sel] * np.sin(np.pi * kk[sel]) * n[sel] ** 4.5)
        spread_raw, spread_res = float(raw.max() / raw.min()), float(res.max() / res.min())
        rows += [("pole_test", e + "|spread_S", "88-98.5", "%.3f" % spread_raw), ("pole_test", e + "|spread_S_sin", "88-98.5", "%.3f" % spread_res)]
        print("pole test %s, D 88-98.5 (%d points): max/min of |S| n^4.5 %.2f, of |S sin(pi k0)| n^4.5 %.3f" % (e, sel.sum(), spread_raw, spread_res))
        bad += 0 if spread_res < 1.15 else 1
    # (4b) local exponents of the residue S sin(pi k0) between the anchor points D 80, 120, 200, 300 (the points with |1/sin| of order 1)
    anchors = [80, 120, 200, 300]
    for e in ENT_U:
        v = [abs(Sv[e][list(Ds).index(d)] * np.sin(np.pi * k0[list(Ds).index(d)])) for d in anchors]
        for a, b in zip(range(3), range(1, 4)):
            rows.append(("pole_exp", e, "%d-%d" % (anchors[a], anchors[b]), "%.2f" % (math.log(v[b] / v[a]) / math.log((anchors[b] - 2) / (anchors[a] - 2)))))
    # (5) the scalings of the singular values of S and of det S
    sS = {i: np.array([t["sigmaS"][i][d] for d in Ds]) for i in "1234"}
    sn = np.abs(np.sin(np.pi * k0))
    det = sS["1"] * sS["2"] * sS["3"] * sS["4"]
    for d in (50, 80, 120, 200, 300, 500.4, 700, 1000):
        if d not in Ds:
            continue
        i = list(Ds).index(d)
        N_ = n[i]
        for nm, v in (("s4_n^0.5", sS["4"][i] * N_ ** 0.5), ("s3_n^4.5_sin", sS["3"][i] * N_ ** 4.5 * sn[i]), ("s2_n^3", sS["2"][i] * N_ ** 3),
                      ("s1_n^3", sS["1"][i] * N_ ** 3), ("s1s2_n^6", sS["1"][i] * sS["2"][i] * N_ ** 6), ("det_n^11_sin", det[i] * N_ ** 11 * sn[i])):
            rows.append(("sv_scaling", nm, d, "%.5g" % v))
    write_csv(o["csv"], "pfit_phase,pfit_phase_rms,pole_fit,assemble,pole_test,sv_scaling,pole_exp", rows)
    for r in rows:
        if r[0] == "pfit_phase":
            print(r)
    return 1 if bad else 0


# ---------------------------------------------------------------- the band's block (section 14.2)

def band_stage(o):
    """B_U = the band's part Jb of J, hp-scaled and on the harmonic basis, rows U (3) by columns (m_h (3), Delta): its three singular values
    b_1 >= b_2 >= b_3 and the overlap of its first left singular vector with the null vector of L_k at the real zero k_0 (the mutation uses
    the real part of the complex zero instead). Writes kind bandU rows; exits 1 if the overlap is below 0.99 at some D in [50, 300]."""
    mp.mp.dps = 40
    import join2_mp as jm
    jm.setprec(200)
    Do = np.array([[float(mp.mpf(str(x))) for x in r] for r in jm.dmat(3, True)])
    Bm = harmonic_bases()[0]
    Bo = np.array([[float(Bm[i, j]) for j in range(3)] for i in range(3)])
    rows, bad = [], 0
    mut = o.get("mutate", "")
    for rec in load_dumps(o["jac"]):
        D = rec["D"]
        r2 = dict(rec)
        r2["J"] = rec["Jb"]
        Jb = to_harmonic(scaled_J(r2))
        B = np.array([[float(Jb[i, j]) for j in (7, 8, 9, 3)] for i in range(3)])
        U, sv, _ = np.linalg.svd(B)
        om, G0, kr, kp = horizon_zeros(rec)
        N = rec["n"] / 2
        al = np.array([float(1 - g) for g in G0])
        be = np.array([float(g + N - 1) for g in G0])
        k = complex(mp.re(kp)) if mut == "band_vec" else float(kr)
        L = float(om) * Do + np.diag(k * al - be)
        v = np.linalg.svd(L.astype(complex))[2][-1].conj()
        v = (v / v[np.argmax(abs(v))]).real if mut != "band_vec" else v.real
        h = Bo.T @ v
        h = h / np.linalg.norm(h)
        ov = float(abs(U[:, 0] @ h))
        n = rec["n"]
        for nm, val in (("b1", sv[0]), ("b2", sv[1]), ("b3", sv[2]), ("overlap_u1_nullvec_k0", ov)):
            rows.append(("bandU", nm, D, "%.6g" % val))
        if 50 <= D <= 300 and ov < 0.99:
            bad += 1
    write_csv(o["csv"], "bandU", rows)
    t = {r[1] + "|" + str(r[2]): float(r[3]) for r in rows}
    Ds = sorted({r[2] for r in rows})
    nn = np.array([d - 2 for d in Ds if d >= 50])
    for nm in ("b2", "b3"):
        y = np.array([t["%s|%s" % (nm, d)] for d in Ds if d >= 50])
        for lo in (50, 120, 300):
            sel = np.array([d >= lo for d in Ds if d >= 50])
            p, _, rms, _ = power_fit(nn[sel], y[sel])
            print("band block %s: p = %.3f (D >= %d, rms of ln %.3f)" % (nm, p, lo, rms))
            rows.append(("bandU_pfit", nm, "D>=%d" % lo, "%.4f" % p))
    # the oscillation of b_2, b_3 itself: local frequency of ln(b n^3) in the windows of 14.3 against pi - 2 Im k_+/n
    zt = read_rows(o["csv"]).get("zero", {}).get("k_plus_im", {})
    nus = np.arange(2.5, 3.5, 0.0005)
    for lo, hi in WINDOWS[:2]:
        sel = [d for d in Ds if lo <= d <= hi]
        nw = np.array([d - 2 for d in sel])
        for nm in ("b2", "b3"):
            yw = np.log(np.array([t["%s|%s" % (nm, d)] for d in sel]) * nw ** 3)
            res = nu_window(nw, yw, nus)
            best = [r for r in res if True][1]    # two harmonics, no 1/n term
            cand = math.pi - (-2 if mut == "kappa_sign" else 2) * float(np.mean([zt[d] for d in sel])) / nw.mean()
            ok = abs(best[0] - cand) <= 0.01
            bad += 0 if ok else 1
            rows.append(("bandU_nu", "%s|%g-%g|nu_fit" % (nm, lo, hi), "", "%.4f" % best[0]))
            rows.append(("bandU_nu", "%s|%g-%g|pi_minus_2Imk_over_n" % (nm, lo, hi), "", "%.4f" % cand))
            print("band block %s, D %g-%g: nu fit %.4f, pi - 2 Im k+/n = %.4f %s" % (nm, lo, hi, best[0], cand, "agree" if ok else "DISAGREE"))
    write_csv(o["csv"], "bandU,bandU_pfit,bandU_nu", rows)
    print("overlap(u1, null vector at k0) over D 50 to 300: min %.5f" % min(float(r[3]) for r in rows if r[1] == "overlap_u1_nullvec_k0" and 50 <= r[2] <= 300))
    return 1 if bad else 0


# ---------------------------------------------------------------- the phase of the oscillation (section 14.3)

WINDOWS = ((50, 56.1), (80, 108.5), (200, 204.1))


def sigma_data():
    """(n, sigma_min n^3 / E) at x_l = 1/sqrt 2 from the repository's join2_band_fine.csv and join2_band.csv"""
    pts = []
    for f in ("join2_band_fine.csv", "join2_band.csv"):
        for r in csv.DictReader(open(os.path.join(HERE, f))):
            if r["M"] == "3" and r["kind"] != "unconverged" and abs(float(r["xl"]) - math.sqrt(0.5)) < 1e-5:
                n = float(r["n"])
                pts.append((n, float(r["sigma_min_hp"]) * n ** 3 / math.exp(float(r["lnE_xl"]))))
    pts.sort()
    return np.array([p[0] for p in pts]), np.log([p[1] for p in pts])


def rms_at(n, y, nu, harm, inv_n):
    """rms of the least-squares fit ln y = a (+ b/n) + harmonics h of the phase nu (n - n_mid)"""
    p = nu * (n - n.mean())
    cols = [np.ones(len(n))] + ([1 / n] if inv_n else []) + [g(h * p) for h in harm for g in (np.cos, np.sin)]
    A = np.column_stack(cols)
    c = lstsq(A, y)
    return float(np.sqrt(np.mean((A @ c - y) ** 2)))


FIT_CHOICES = (((1, 2), True), ((1, 2), False), ((1, 2, 3), True))


def nu_window(n, y, nus):
    """the local frequency nu = d(phase)/dn of the fit over a window, for each fit choice (harmonics, 1/n term): (best nu, interval
    where the rms is within 1.5 times its minimum); the two-harmonic fits with fewer parameters than points only"""
    out = []
    for harm, inv_n in FIT_CHOICES:
        if len(n) <= 2 + 2 * len(harm) + inv_n + 1:
            continue
        r = np.array([rms_at(n, y, nu, harm, inv_n) for nu in nus])
        ok = nus[r <= max(1.5 * r.min(), r.min() + 1e-4)]
        out.append((float(nus[int(np.argmin(r))]), float(ok.min()), float(ok.max()), float(r.min())))
    return out


def phase_stage(o):
    t = read_rows(o["csv"])
    mut = o.get("mutate", "")
    Dz = np.array(sorted(t["zero"]["k_real"]))
    nz = Dz - 2
    kpi = np.array([t["zero"]["k_plus_im"][d] for d in Dz])
    k0 = np.array([t["zero"]["k_real"][d] for d in Dz])
    n, y = sigma_data()
    nus = np.arange(2.5, 3.5, 0.0005)
    rows, bad = [], 0
    for lo, hi in WINDOWS:
        sel = (n + 2 >= lo) & (n + 2 <= hi)
        nw, yw = n[sel], y[sel]
        res = nu_window(nw, yw, nus)
        best = res[0][0]
        a, b = min(r[1] for r in res), max(r[2] for r in res)
        n_mid = float(nw.mean())
        w = np.argsort(abs(nz - n_mid))[:6]
        im = float(np.mean(kpi[w]))
        dk0 = float(lstsq(np.column_stack([np.ones(6), nz[w]]), k0[w])[1])
        kap = 2 * im * (-1 if mut == "kappa_sign" else 1)
        nu_c = math.pi - kap / n_mid
        nu_b = 3 * math.pi - 4 * math.pi * dk0
        nu_a = 2 * math.pi * dk0
        tag = "%g-%g" % (lo, hi)
        okc = a <= nu_c <= b
        bad += 0 if okc else 1
        rows += [("nu_fit", "%s|n_mid" % tag, tag, "%.2f" % n_mid), ("nu_fit", "%s|points" % tag, tag, "%d" % len(nw)),
                 ("nu_fit", "%s|nu_best" % tag, tag, "%.4f" % best), ("nu_fit", "%s|nu_lo" % tag, tag, "%.4f" % a),
                 ("nu_fit", "%s|nu_hi" % tag, tag, "%.4f" % b),
                 ("nu_fit", "%s|kappa_pi_best" % tag, tag, "%.2f" % (n_mid * (math.pi - best))),
                 ("nu_fit", "%s|kappa_pi_lo" % tag, tag, "%.2f" % (n_mid * (math.pi - b))),
                 ("nu_fit", "%s|kappa_pi_hi" % tag, tag, "%.2f" % (n_mid * (math.pi - a))),
                 ("nu_der", "%s|kappa_2Im_kplus" % tag, tag, "%.3f" % kap), ("nu_der", "%s|nu_C" % tag, tag, "%.4f" % nu_c),
                 ("nu_der", "%s|nu_C_inside" % tag, tag, "%d" % okc),
                 ("nu_der", "%s|nu_A_2pi_dk0" % tag, tag, "%.4f" % nu_a), ("nu_der", "%s|nu_A_inside" % tag, tag, "%d" % (a <= nu_a <= b)),
                 ("nu_der", "%s|nu_B_3pi_4pi_dk0" % tag, tag, "%.4f" % nu_b), ("nu_der", "%s|nu_B_inside" % tag, tag, "%d" % (a <= nu_b <= b))]
        print("D %s: n %.1f  nu fit %.4f [%.4f, %.4f] (kappa at f = pi: %.2f [%.2f, %.2f])  derived kappa = 2 Im k+ = %.2f -> nu %.4f %s;"
              " 2 pi dk0/dn %.4f %s; 3 pi - 4 pi dk0/dn %.4f %s" % (
                  tag, n_mid, best, a, b, n_mid * (math.pi - best), n_mid * (math.pi - b), n_mid * (math.pi - a), kap, nu_c,
                  "inside" if okc else "OUTSIDE", nu_a, "inside" if a <= nu_a <= b else "OUTSIDE", nu_b, "inside" if a <= nu_b <= b else "OUTSIDE"))
    write_csv(o["csv"], "nu_fit,nu_der", rows)
    return 1 if bad else 0


# ---------------------------------------------------------------- symbolic checks (section 14.4)

def sym_stage(o):
    """sympy checks: (1) D_o of the M = 3 half grid is a [[0, 1, 1], [-1, 0, 1], [-1, -1, 0]] with a = 1/sqrt 3 (against join2_mp.dmat to 1e-50),
    (2) det(x + w D_o) = x (x^2 + w^2), so the zeros of det L_k at constant alpha, beta are k = beta/alpha and (beta -+ i w)/alpha,
    (3) det [[A, B], [C, D]] = det D det(A - B D^-1 C) for generic 2 x 2 blocks. The mutation flips one sign of D_o."""
    import sympy as sp
    import join2_mp as jm
    mp.mp.dps = 60
    jm.setprec(250)
    a = 1 / sp.sqrt(3)
    Do = a * sp.Matrix([[0, 1, 1], [-1, 0, 1], [-1, -1, 0]])
    if o.get("mutate") == "sym_wrong":
        Do[0, 1] = -Do[0, 1]
    num = jm.dmat(3, True)
    e1 = max(abs(mp.mpf(str(num[i, j])) - mp.mpf(str(sp.N(Do[i, j], 60)))) for i in range(3) for j in range(3))
    x, w, al, be, k = sp.symbols("x w alpha beta k")
    d2 = sp.expand((x * sp.eye(3) + w * Do).det() - x * (x ** 2 + w ** 2))
    zs = sp.solve(sp.Eq(((k * al - be) * sp.eye(3) + w * Do).det(), 0), k)
    want = {sp.simplify(be / al), sp.simplify((be + sp.I * w) / al), sp.simplify((be - sp.I * w) / al)}
    A_, B_, C_, D_ = (sp.Matrix(2, 2, sp.symbols("%s0:4" % c)) for c in "abcd")
    big = sp.Matrix(sp.BlockMatrix([[A_, B_], [C_, D_]]))
    e3 = sp.simplify(big.det() - D_.det() * (A_ - B_ * D_.inv() * C_).det())
    ok = (e1 < mp.mpf("1e-50")) and d2 == 0 and {sp.simplify(z) for z in zs} == want and e3 == 0
    print("sym 1: D_o against join2_mp.dmat: %s" % mp.nstr(e1, 3))
    print("sym 2: det(x + w D_o) - x (x^2 + w^2) = %s; zeros in k: %s" % (d2, sorted(str(sp.simplify(z)) for z in zs)))
    print("sym 3: block determinant identity residual: %s" % e3)
    print("sym: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


# ---------------------------------------------------------------- the homotopy

def follow(eval_, L, y, s, tau, h, step0, y0, F0, tolc, o, log, out, final, jm):
    """pseudo-arclength continuation of H(y, s) = G(y) - (1 - s) F0 = 0 from (y, s) with tangent tau (None: start at s = 0);
    eval_(y, jac) returns (G, Jy); final(y, s) is tried once s > 0.98 and returns a result or None. Returns (result, events, steps)."""
    def bordered(Jy, t):
        A = jm.zeros(L + 1, L + 1)
        A[:L, :L] = Jy
        A[:L, L] = F0
        A[L, :] = t
        return A

    def tangent(Jy, tprev):
        A = bordered(Jy, tprev)
        rhs = jm.zeros(L + 1, 1)
        rhs[L, 0] = mpfr(1)
        v = jm.solve_mat(A, rhs)[:, 0]
        return v / gmpy2.sqrt(sum(x * x for x in v))

    result = None
    G, Jy = eval_(y)
    if tau is None:
        # start: ds > 0, dy = -Jy^-1 F0 ds (the natural direction)
        tprev = jm.zeros(L + 1)
        tprev[L] = mpfr(1)
        tau = tangent(Jy, tprev)
    step, nfail, ds_prev = step0, 0, tau[L]
    tau_prev, h_prev = None, None
    t00 = time.time()
    events = []
    while step < int(o.get("maxsteps", 4000)):
        # predictor; chord corrector with the bordered Jacobian at the last accepted point (one J per step)
        xp = np.concatenate([y, [s]]) + h * tau
        if tau_prev is not None:
            xp = xp + (h * h / (2 * h_prev)) * (tau - tau_prev)   # the curvature of the last step, to cut the corrector's iterations
        Ainv = jm.solve_mat(bordered(Jy, tau), np.eye(L + 1, dtype=object) * mpfr(1) + jm.zeros(L + 1, L + 1))
        x = xp.copy()
        ok = False
        nH_prev = None
        newton_corr = o.get("corr") == "newton"
        for it in range(8 if newton_corr else 30):
            if newton_corr:
                G, Jx = eval_(x[:L])
                Ainv = jm.solve_mat(bordered(Jx, tau), np.eye(L + 1, dtype=object) * mpfr(1) + jm.zeros(L + 1, L + 1))
            else:
                G, _ = eval_(x[:L], jac=False)
            H = G - (1 - x[L]) * F0
            nH = jm.maxabs(H)
            cons = sum(tau[i] * (x[i] - xp[i]) for i in range(L + 1))
            if nH < tolc and abs(cons) < tolc:
                ok = True
                break
            if nH_prev is not None and nH > nH_prev:
                break
            nH_prev = nH
            rhs = np.concatenate([-H, [-cons]])
            x = x + Ainv.dot(rhs)
        its = it
        if not ok:
            h = h / 2
            nfail += 1
            log("  corrector failed (|H| %.2e after %d): h -> %.3e" % (float(nH), its, float(h)))
            if h < mpfr("1e-12"):
                log("STALLED: h below 1e-12 at s = %s" % mp.nstr(jm.to_mp(s), 15))
                break
            continue
        s_prev = s
        y, s = x[:L], x[L]
        step += 1
        G, Jy = eval_(y)
        tnew = tangent(Jy, tau)
        turning = bool(tnew[L] * ds_prev < 0)
        s_fold = None
        if turning:
            # the cubic Hermite interpolant of s along the last step (values and tangent components at both ends): its extremum
            hh = float(h)
            f0, f1, d0, d1 = float(s_prev), float(s), float(ds_prev), float(tnew[L])
            hv = lambda u: ((2 * u ** 3 - 3 * u ** 2 + 1) * f0 + (u ** 3 - 2 * u ** 2 + u) * hh * d0 + (-2 * u ** 3 + 3 * u ** 2) * f1
                            + (u ** 3 - u ** 2) * hh * d1)
            us = [i / 4000 for i in range(4001)]
            vals = [hv(u) for u in us]
            s_fold = max(vals) if d0 > 0 else min(vals)
        rec = dict(step=step, s=mp.nstr(jm.to_mp(s), 20), arc=float(h), its=its, ds=float(tnew[L]), ymax=float(jm.maxabs(y)),
                   H=float(nH), seconds=time.time() - t00)
        if turning:
            S, Vt, U = jm.svd(Jy)
            rec["s_fold"] = s_fold
            rec["sigma_min_Jy"] = mp.nstr(S[L - 1], 8)
            rec["null_vec"] = [mp.nstr(Vt[L - 1, j], 6) for j in range(L)]
            events.append(rec)
            log("  TURNING POINT of s at s = %s (cubic Hermite estimate of the fold %.6f): sigma_min(J_y) %s" % (rec["s"], s_fold, rec["sigma_min_Jy"]))
        log("step %d: s %s  h %.2e  ds %.3e  max|y| %.3e  its %d  |H| %.1e  %.0f s" % (
            step, rec["s"], float(h), float(tnew[L]), rec["ymax"], its, float(nH), rec["seconds"]))
        tau_prev, h_prev = tau, h
        tau, ds_prev = tnew, tnew[L]
        if newton_corr:
            h = h * (mpfr("3") if its <= 4 else (mpfr("0.5") if its >= 7 else 1))
        else:
            h = h * (mpfr("1.6") if its <= 14 else (mpfr("0.6") if its >= 24 else 1))
        if h > mpfr(o.get("hmax", "1e6")):
            h = mpfr(o.get("hmax", "1e6"))
        if step % 3 == 0:
            json.dump(dict(y=[mp.nstr(jm.to_mp(v), 100) for v in y], s=mp.nstr(jm.to_mp(s), 100), tau=[mp.nstr(jm.to_mp(v), 100) for v in tau],
                           y0=[mp.nstr(jm.to_mp(v), 100) for v in y0], F0s=[mp.nstr(jm.to_mp(v), 100) for v in F0], h=mp.nstr(jm.to_mp(h), 20),
                           step=step), open(out + "_ckpt.json", "w"))
        if s > mpfr("0.98") and not o.get("nofinal"):
            res = final(y, s)
            if res is not None:
                result = res
                break
    return result, events, step


def homotopy(o):
    """Newton homotopy H(y, s) = R F(z(y)) - (1 - s) R F(z0), s: 0 -> 1, followed by pseudo-arclength continuation (Keller's bordered
    tangent and corrector) in x = (y, s). Every accepted point is logged; a sign change of ds along the path is a turning point of
    s, recorded with sigma_min of R J C there and its right singular vector. At s >= 1 the run ends with Newton on F = 0."""
    import join2_band as jb
    import join2_mp as jm
    bits = int(o.get("bits", 420))
    jm.setprec(bits)
    M = int(o.get("M", 5))
    d = json.load(open(o["from"]))
    D = float(o.get("D", d["D"]))
    xl = o.get("xl", "0.7")
    K = int(o.get("K", d["K"]))
    ks = jb.order_ks(D)
    out = o["out"]
    logf = open(out + ".log", "a")

    def log(*a):
        t = " ".join(str(x) for x in a)
        print(t, flush=True)
        logf.write(t + "\n")
        logf.flush()

    Jn = jm.Join(D, M, xl=xl, ks=ks, K=K, a=0)
    n = Jn.n
    L = 3 * M + 1
    R, C = jm.scale_vectors(n, M)
    z3 = np.array([mpfr(x) for x in d["z"]], dtype=object)
    if "resume" in o:
        r = json.load(open(o["resume"]))
        y = np.array([mpfr(x) for x in r["y"]], dtype=object)
        s = mpfr(r["s"])
        tau = np.array([mpfr(x) for x in r["tau"]], dtype=object)
        y0 = np.array([mpfr(x) for x in r["y0"]], dtype=object)
        F0 = np.array([mpfr(x) for x in r["F0s"]], dtype=object)
        h = mpfr(r["h"])
        step0 = r["step"]
    else:
        z0 = jm.start_from_state((z3, d["M"]), M)
        y0 = jm.to_scaled(z0, n, M)
        Fz, _ = Jn.rows(jm.from_scaled(y0, n, M), jac=False)
        F0 = np.array([R[i] * Fz[i] for i in range(L)], dtype=object)
        y, s, tau, h, step0 = y0.copy(), mpfr(0), None, mpfr(o.get("h0", "1e-2")), 0
    log("homotopy D %g M %d xl %s ks %d K %d: |F0s| max %.3e  %s" % (D, M, xl, ks, K, float(jm.maxabs(F0)), time.strftime("%H:%M:%S", time.gmtime())))
    tolc = mpfr(o.get("tolc", "1e-30"))

    def eval_(yv, jac=True):
        z = jm.from_scaled(yv, n, M)
        F, J = Jn.rows(z, jac=jac)
        G = np.array([R[i] * F[i] for i in range(L)], dtype=object)
        if not jac:
            return G, None
        Jy = np.array([[R[i] * J[i, j] * C[j] for j in range(L)] for i in range(L)], dtype=object)
        return G, Jy

    def final(yv, sv):
        z, st, rr = jm.newton(Jn, jm.from_scaled(yv, n, M), mpfr(o.get("tol", "1e-70")), it_max=14, log=log)
        F, _ = Jn.rows(z, jac=False)
        if jm.maxabs(F) < mpfr("1e-60"):
            log("CONVERGED: max|F| %.3e after %d Newton steps" % (float(jm.maxabs(F)), st))
            json.dump(dict(D=D, M=M, xl=xl, ks=ks, K=K, bits=bits, z=[mp.nstr(jm.to_mp(v), 80) for v in z], F=float(jm.maxabs(F))),
                      open(out + "_solution.json", "w"))
            return z
        log("  Newton at s = %s did not converge (max|F| %.3e)" % (mp.nstr(jm.to_mp(sv), 12), float(jm.maxabs(F))))
        return None

    result, events, step = follow(eval_, L, y, s, tau, h, step0, y0, F0, tolc, o, log, out, final, jm)
    json.dump(dict(events=events, steps=step), open(out + "_events.json", "w"))
    log("done %s" % time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))


def selftest(mut):
    """checks with a known answer (each can fail; --mutate=rows|scale_power|planted_power|pole_sign|kappa_sign|fold, exit 1): (1) the Schur
    complement of a planted matrix, (2) the scaling's powers of n, (3) a planted power read back by power_fit, (4) a planted pole read
    back by pole_fit, (5) a planted phase read back by the window fit and the derived kappa, (6) the continuation on a toy map with two
    known turning points"""
    import join2_mp as jm
    mp.mp.dps = 50
    ok = True
    rng = np.random.RandomState(7)
    # 1
    Jll = rng.randn(6, 6) + 4 * np.eye(6)
    Jsl, Jls, St = 0.1 * rng.randn(4, 6), 0.1 * rng.randn(6, 4), rng.randn(4, 4)
    Jss = St + Jsl @ np.linalg.solve(Jll, Jls)
    Jh = mp.zeros(10, 10)
    for a, ra in enumerate(SMALL_ROWS):
        for b, cb in enumerate(SMALL_COLS):
            Jh[ra, cb] = Jss[a, b]
        for b, cb in enumerate(LARGE_COLS):
            Jh[ra, cb] = Jsl[a, b]
    for a, ra in enumerate(LARGE_ROWS):
        for b, cb in enumerate(SMALL_COLS):
            Jh[ra, cb] = Jls[a, b]
        for b, cb in enumerate(LARGE_COLS):
            Jh[ra, cb] = Jll[a, b]
    S, _, prod = schur(Jh, "rows" if mut == "rows" else "")
    e1 = max(abs(float(S[i, j]) - St[i, j]) for i in range(4) for j in range(4))
    print("1 Schur complement of a planted matrix: max error %.2e" % e1)
    ok &= e1 < 1e-12
    # 2
    ex = {}
    for N_ in (100.0, 400.0):
        Js = scaled_J(dict(n=N_, J=[["1"] * 10 for _ in range(10)]), "scale_power" if mut == "scale_power" else "")
        ex[N_] = Js
    ep = [[float(mp.log(ex[400.0][i, j] / ex[100.0][i, j]) / mp.log(4)) for j in range(10)] for i in range(10)]
    want = [0.5] * 6 + [1.0] * 3 + [0.0]
    wcol = [-0.5] * 3 + [-1.0] * 3 + [-0.5] * 3 + [0.0]
    e2 = max(abs(ep[i][j] - want[i] - wcol[j]) for i in range(10) for j in range(10))
    print("2 scaling powers (rows 1/2, 1/2, 1, 0; columns -1/2, -1, -1/2, 0): max error %.2e" % e2)
    ok &= e2 < 1e-9
    # 3
    Dg = np.array([120., 150, 200, 250, 300, 400, 500, 700, 1000])
    ng = Dg - 2
    pp = -2.0 if mut == "planted_power" else -3.0
    y3 = ng ** pp * (1 + 0.1 * np.cos(np.pi * ng - 6.2 * np.log(ng)))
    p3, _, r3, _ = power_fit(ng, y3)
    print("3 planted n^-3 read back: p %.4f (rms %.3g)" % (p3, r3))
    ok &= abs(p3 + 3) < 0.05
    # 4
    nd = np.arange(80.0, 130.0, 0.5)
    k0 = nd / 2 + 0.49 * np.log(nd) + 2.0
    y4 = 5e5 * nd ** -4.5 / np.sin(np.pi * k0) + 20 * nd ** -3.0
    r4 = pole_fit(nd, y4, k0, np.arange(-5.0, -4.0, 0.05), np.arange(-3.5, -2.4, 0.1), "pole_sign" if mut == "pole_sign" else "")
    print("4 planted pole: a %.2f b %.2f rho %.4g tau %.4g (rel rms %.2e)" % (r4[1], r4[2], r4[3], r4[4], r4[0]))
    ok &= abs(r4[1] + 4.5) < 0.05 and r4[3] > 0 and abs(r4[4] - 20) < 2
    # 5
    n5, _ = sigma_data()
    sg = -1 if mut == "kappa_sign" else 1
    nus = np.arange(2.5, 3.5, 0.0005)
    ok5 = True
    for lo, hi in WINDOWS:
        w = n5[(n5 + 2 >= lo) & (n5 + 2 <= hi)]
        y5 = 0.2 * np.cos(np.pi * w - sg * 6.2 * np.log(w)) + 0.05 * np.cos(2 * np.pi * w - sg * 12.4 * np.log(w)) + 0.3 / w
        res = nu_window(w, y5, nus)
        a, b = min(r[1] for r in res), max(r[2] for r in res)
        nu_c = math.pi - 6.2 / w.mean()
        inside = a <= nu_c <= b
        print("5 planted phase pi n - 6.2 ln n, D %g-%g: nu fit %.4f [%.4f, %.4f], pi - 6.2/n_mid %.4f %s" % (lo, hi, res[0][0], a, b, nu_c, "inside" if inside else "OUTSIDE"))
        ok5 &= inside
    ok &= ok5
    # 6
    jm.setprec(200)
    F = lambda y: y ** 3 - 3 * y + mpfr("2.5")
    y0 = np.array([mpfr("1.2")], dtype=object)
    F0 = np.array([F(y0[0])], dtype=object)

    def eval_(yv, jac=True):
        G = np.array([F(yv[0])], dtype=object)
        return (G, np.array([[3 * yv[0] ** 2 - 3]], dtype=object)) if jac else (G, None)

    def final(yv, sv):
        yy = yv[0]
        for _ in range(30):
            yy = yy - F(yy) / (3 * yy ** 2 - 3)
        return yy if abs(F(yy)) < mpfr("1e-60") else None

    res, ev, st = follow(eval_, 1, y0.copy(), mpfr(0), None, mpfr("0.05"), 0, y0, F0, mpfr("1e-30"), dict(maxsteps=400, hmax="2"), lambda *a: None, os.path.join(tempfile.mkdtemp(), "toy"), final, jm)
    s_expect = [1 - 0.5 / float(F0[0]), 1 - 4.5 / float(F0[0])]
    if mut == "fold":
        s_expect[1] = s_expect[0]
    got = [r["s_fold"] for r in ev]
    root = float(res) if res is not None else float("nan")
    print("6 toy continuation: turning points of s %s (exact %s), final root %.10f (the real root of y^3 - 3y + 5/2: %.10f)" % (
        ["%.8f" % g for g in got], ["%.8f" % g for g in s_expect], root, float(np.roots([1, 0, -3, 2.5]).real.min())))
    ok &= len(got) == 2 and all(abs(a - b) < 1e-4 for a, b in zip(got, s_expect)) and abs(root - float(np.roots([1, 0, -3, 2.5]).real.min())) < 1e-12
    print("selftest: %s mutate=%s" % ("PASS" if ok else "FAIL", mut or "none"))
    return 0 if ok else 1


def jy_spectrum(o):
    """sigma(R J C) and the right singular vector of the smallest, at the point y of a homotopy checkpoint (--ckpt) of the M = 5 join
    at --D (the homotopy's own x_l, ks and K): the null vector of a fold is read here"""
    import join2_band as jb
    import join2_mp as jm
    jm.setprec(int(o.get("bits", 420)))
    M, D = int(o.get("M", 5)), float(o["D"])
    r = json.load(open(o["ckpt"]))
    Jn = jm.Join(D, M, xl=o.get("xl", "0.7"), ks=jb.order_ks(D), K=int(o.get("K", 300)), a=0)
    y = np.array([mpfr(x) for x in r["y"]], dtype=object)
    R, C = jm.scale_vectors(Jn.n, M)
    F, J = Jn.rows(jm.from_scaled(y, Jn.n, M))
    L = 3 * M + 1
    Jy = np.array([[R[i] * J[i, j] * C[j] for j in range(L)] for i in range(L)], dtype=object)
    S, Vt, U = jm.svd(Jy)
    names = ["p1_%d" % i for i in range(M)] + ["c0_%d" % i for i in range(M)] + ["mh_%d" % i for i in range(M)] + ["Delta"]
    print("step %s, s = %s" % (r["step"], r["s"][:12]))
    print("singular values of R J C: " + " ".join(mp.nstr(x, 4) for x in S))
    v = [Vt[L - 1, j] for j in range(L)]
    print("right singular vector of the smallest: " + " ".join("%s %s" % (names[j], mp.nstr(v[j], 4)) for j in range(L)))
    json.dump(dict(step=r["step"], s=r["s"], sigma=[mp.nstr(x, 8) for x in S], null=[mp.nstr(x, 8) for x in v], names=names), open(o["out"], "w"))


def newton_ckpt(o):
    """Newton on F = 0 of the M = 5 join from the point y of a homotopy checkpoint (--ckpt), at --D: the last stage of a path that
    ends near s = 1; prints max|F| at each step and exits 0 only if max|F| <= 1e-60"""
    import join2_band as jb
    import join2_mp as jm
    jm.setprec(int(o.get("bits", 420)))
    M, D = int(o.get("M", 5)), float(o["D"])
    r = json.load(open(o["ckpt"]))
    Jn = jm.Join(D, M, xl=o.get("xl", "0.7"), ks=jb.order_ks(D), K=int(o.get("K", 300)), a=0)
    y = np.array([mpfr(x) for x in r["y"]], dtype=object)
    z, st, rr = jm.newton(Jn, jm.from_scaled(y, Jn.n, M), mpfr("1e-70"), it_max=int(o.get("its", 14)), log=print)
    F, _ = Jn.rows(z, jac=False)
    print("Newton from the checkpoint (step %s, s = %s): max|F| %.3e after %d steps" % (r["step"], r["s"][:10], float(jm.maxabs(F)), st))
    return 0 if jm.maxabs(F) <= mpfr("1e-60") else 1


def main():
    o, pos = opts(sys.argv[1:])
    if "selftest" in o:
        sys.exit(selftest(o.get("mutate", "")))
    cmd = pos[0] if pos else ""
    if cmd == "dump":
        dump(o, pos[1:])
    elif cmd == "sym":
        sys.exit(sym_stage(o))
    elif cmd == "newton":
        sys.exit(newton_ckpt(o))
    elif cmd == "jy":
        jy_spectrum(o)
    elif cmd == "band":
        sys.exit(band_stage(o))
    elif cmd == "phase":
        sys.exit(phase_stage(o))
    elif cmd == "fit":
        sys.exit(fit_stage(o))
    elif cmd == "zeros":
        zeros_stage(o)
    elif cmd == "schur":
        schur_stage(o)
    elif cmd == "homotopy":
        homotopy(o)
    else:
        sys.exit("usage: see the module docstring")


if __name__ == "__main__":
    main()
