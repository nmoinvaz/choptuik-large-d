#!/usr/bin/env python3
"""review_d100_run.py: an independent check of the closing test at D = 100 in the weighted norm (#89, proof/A_far_d100_run_review.md).

    review_d100_run.py fields  RAW                       my recursion for the center's fields against the pickle's, F(center), and d Phi against central differences
    review_d100_run.py join    RAW                       my own join of the block's, the defect's and D2's constants (no import of far_weighted_block_join)
    review_d100_run.py period  RAW DELTA_CSV             2 pi/omega with its error, against hp/data/delta_all.csv
    review_d100_run.py cone    RAW                       the light cone of the zero: the four rows in the l1 norm, e |c|^2 < rho and Y(0, 1) != 0
    review_d100_run.py planted RAW                       the four rows against my recursion on moved centers
    review_d100_run.py cols    RAW WORK [--numax=83 --procs=4]     the columns of d Phi (about 2 min on 4 processes, 1.9 GB of files in WORK)
    review_d100_run.py bounds  RAW WORK [--numax=83 --out=lower.json]   a_dag, a, b, c, d of the section from those columns (about 3 min, under 5 GB)
    review_d100_run.py all     RAW DELTA_CSV --lower=lower.json --csv=data/review_d100_run.csv     join, cone, period and, with --lower, the block lower bounds; writes the table
    --mutate=wrongcenter|noG2|nosectiona|nosection|iterf|sha|cone1.4|rows|col     each must exit 1 (join and all; cone; planted; all with --lower)
RAW is a copy of the raw folder I89-d100-block (dh610/blk_full3.json, mm5/xf3_90_33_J90.json, mm5/d2r_90_169.json, c90_73r_90_100.npz).
python-flint balls at 200 bits; float64 for lambda, the center's fields and the columns of d Phi.  No np.longdouble, so ARM Macs run it.  Exit 1 when the test does not close (also under every --mutate)."""
import csv
import time
import hashlib
import json
import math
import os
import sys

import numpy as np
from flint import arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
MUT = KW.get("mutate")
up = lambda x: arb(arb(x).upper())  # noqa: E731
SHA = "7600ed7d3dbf26518117171e08d5dc6ce10c5574b86525a99a5591d0c2008781"


def cert(quantity, sigma=None, J0=90, center="c90_73r_90_100.npz"):
    with open(os.path.join(HERE, "data", "far_weighted_cert.csv")) as f:
        hit = [r["certified_bound"] for r in csv.DictReader(f) if r["center"] == center and int(r["J0"]) == J0 and r["quantity"] == quantity
               and ((r["sigma"] == "") if sigma is None else (r["sigma"] != "" and float(r["sigma"]) == sigma))]
    assert len(hit) == 1, (quantity, hit)
    return arb(hit[0])


def hyp(*v):
    return up(sum((arb(x) ** 2 for x in v), arb(0)).sqrt())


def G2(lam):
    """sup (||Y||_w + |omega|)^2 over |x|_* <= 1: ||Y_B||^2 + omega^2 <= 1, ||Y_F|| <= 1/lam, ||Y||_w^2 = ||Y_B||^2 + ||Y_F||^2.  With y = ||Y_B||,
    f(y) = sqrt(y^2 + lam^-2) + sqrt(1 - y^2) has f' = y (1/sqrt(y^2 + lam^-2) - 1/sqrt(1 - y^2)) <= 0 as long as lam < 1 (lam^-2 > 1 - 2 y^2 is not needed: 1/lam^2 + y^2 > 1 - y^2 for lam <= 1),
    so the maximum is at y = 0 and G = 1 + 1/lam.  For lam > 1 Cauchy-Schwarz gives 2 (1 + lam^-2), attained at y^2 = (1 - lam^-2)/2."""
    if MUT == "noG2": return arb(1)
    return (1 + 1 / lam) ** 2 if lam <= 1 else 2 * (1 + 1 / lam ** 2)


def load(raw):
    with open(os.path.join(raw, "dh610", "blk_full3.json")) as f: blk = json.load(f)
    with open(os.path.join(raw, "mm5", "xf3_90_33_J90.json")) as f: xf = json.load(f)
    with open(os.path.join(raw, "mm5", "d2r_90_169.json")) as f: d2 = json.load(f)
    with open(os.path.join(raw, "join_full3.json")) as f: theirs = json.load(f)
    if MUT == "sha": xf["center_sha256"] = xf["center_sha256"][:-1] + "0"
    for name, got in (("blk", blk["meta"]["center"]), ("xf", xf["center_sha256"]), ("d2", d2["center_sha256"]), ("join", theirs["center_sha256"])):
        assert got == SHA, f"{name} records another center: {got}"
    for p in ("dh610", "mm5"):
        assert hashlib.sha256(open(os.path.join(raw, p, "c90_73r_90_100.npz"), "rb").read()).hexdigest() == SHA, p
    return blk, xf, d2, theirs


def constants(blk, xf, d2, theirs, iterf):
    """a, a_dag, b, c, d, |X'PF|, rest with the section's errors; iterf is the iteration's factor on the base term (2.979 in the run: 1.5 in the block's `errors`, times 1.986)"""
    H, E, T = blk["hat"], dict(blk["err"]), blk["tail"]
    if MUT == "iterf": iterf *= 1.02
    f2 = max(1.0, iterf / 1.5)
    assert f2 <= 2, "the defect's section takes 2 times the block program's iteration term (which holds the factor 1.5 already), so f2 = iterf/1.5 must be at most 2"
    E["iter"] *= f2; E["iter_omega"] *= f2
    if MUT == "nosection": E = {k: (0.0 if k.startswith(("round", "iter", "field", "leave")) and not k.endswith("sigma") else v) for k, v in E.items()}
    core = arb(E["round"]) + E["iter"] + E["field"]; om = arb(E["round_omega"]) + E["iter_omega"] + E["field_omega"]
    ad = arb(H["a_dag"])
    e_bb = hyp(core + E["leave_bb"], om + E["leave_omega_b"]); e_N = up(core + E["leave_blk"]); e_c = hyp(core + E["leave_out_b"], om + E["leave_omega"]); e_d = up(core + E["leave_out"])
    a = up(H["a"] + ad * e_bb) if MUT != "nosectiona" else arb(H["a"])
    bN = up(H["bN"] + ad * e_N)
    ch, cp = theirs["c_omega_harm"], theirs["c_omega_pow"]
    c = hyp(H["c"] + e_c, T["c_harm"][0], T["c_pow"][0], ch, cp)
    tN = hyp(H["dN"] + e_d, T["d_harm"][0], T["d_pow"][0])
    d2v = arb(next(r["bound"] for r in d2["rows"] if r["J0"] == 90 and r["quantity"] == "D2_sqrtCR_nu1_169"))
    dH = cert("Lemma_C_far_Op", 0.0)
    b = hyp(bN, blk["bQ_cert"][0]); d = hyp(tN, d2v, dH)
    block = arb(xf["block"]) if MUT != "wrongcenter" else arb("4.837e-13") * (1 + a) / (1 + arb(xf["a"]))
    xfv = up(block * ((1 + a) / (1 + arb(xf["a"])) if a > xf["a"] else 1)) if MUT != "wrongcenter" else block
    return dict(a=a, a_dag=ad, b=b, c=c, d=d, xf=xfv, rest=arb(xf["rest"]), bN=bN, tN=tN, D2=d2v, dH=dH, e_bb=e_bb, e_N=e_N, e_c=e_c, e_d=e_d, c_sec=up(H["c"] + e_c), d_sec=up(H["dN"] + e_d))


def kz2(s):
    """K Z2~ on the ball ||Y||_w + |omega| <= s, from the certified row at S = 0.01 only (8 q K there, so 2 q K = row/4) and Cauchy's S^2/(S - K s)^2"""
    K = cert("K_all", None); row = cert("K_Z2_S0.01", 0.0); S = arb(1) / 100
    assert K * s < S / 2
    return up(row / 4 * S ** 2 / (S - K * s) ** 2)


def test(k, lams=None):
    f = {x: float(k[x]) for x in ("a", "b", "c", "d", "xf", "rest")}
    lam = np.geomspace(0.05, 20, 400001)
    Z = np.maximum(f["a"] + f["b"] / lam, lam * f["c"] + f["d"])
    g2 = np.where(lam <= 1, (1 + 1 / lam) ** 2, 2 * (1 + 1 / lam ** 2)) if MUT != "noG2" else np.ones_like(lam)
    score = np.where(Z < 1, (1 - np.minimum(Z, 1)) ** 2 / (np.maximum(f["xf"], lam * f["rest"]) * g2), 0.0)
    if not score.max() > 0: return dict(k, ok=False, why="Z >= 1 at every lambda")
    lam = arb(float(lam[int(np.argmax(score))]))
    Zv = up(max(up(k["a"] + k["b"] / lam), up(lam * k["c"] + k["d"]), key=lambda v: float(v)))
    R = up(max(k["xf"], up(lam * k["rest"]), key=lambda v: float(v)))
    assert Zv < 1 and lam < k["a_dag"]
    r = up(2 * R / (1 - Zv)); g2v = up(G2(lam)); s = up(g2v.sqrt() * r); kz = kz2(s)
    m = (1 - Zv) ** 2 / (2 * R * k["a_dag"] * kz * g2v)
    return dict(k, ok=bool(m > 1), lam=lam, Z=Zv, R=R, radius=r, ball=s, KZ2=kz, G2=g2v, margin=arb(m.lower()))


def run_join(raw, iterf=None):
    blk, xf, d2, theirs = load(raw)
    k = constants(blk, xf, d2, theirs, theirs["iter_factor"] if iterf is None else iterf)
    t = test(k)
    return t, theirs


KEYS = ("a", "b", "a_dag", "c", "d", "xf", "rest", "lam", "Z", "R", "radius", "KZ2", "G2", "margin")


def show(t, theirs):
    print(f"{'':8s}{'mine':>16s}{'the join':>16s}{'rel diff':>11s}")
    for key in KEYS:
        if key not in t: continue
        mine = float(t[key]); other = theirs.get(key); rel = (mine - other) / other
        print(f"{key:8s}{mine:16.9g}{other:16.9g}{rel:11.2e}")
    print("CLOSES" if t["ok"] else f"DOES NOT CLOSE {t.get('why', '')}")


TOL = dict(a=1e-6, b=1e-6, a_dag=1e-6, c=1e-6, d=1e-6, xf=1e-6, rest=1e-6, Z=1e-3, G2=1e-3, margin=0.02)


def agrees(t, theirs):
    """my constants against the join's: the block's, the defect's and D2's constants to 1e-6 (they are one arithmetic on the same inputs), Z, G^2 and the margin to what the
    best lambda and my own K Z2~ (from the S = 0.01 row, 1% larger) move"""
    bad = [k for k, tol in TOL.items() if k in t and abs(float(t[k]) / theirs[k] - 1) > tol]
    if bad: print("DISAGREES with the join on", ", ".join(bad))
    return not bad


def run_period(raw, delta_csv, t):
    """2 pi/omega of the center in balls, the largest change |d omega| <= radius allows (omega is in the block's norm with weight 1), and the CSV's decimal at D = 100.0"""
    z = np.load(os.path.join(raw, "dh610", "c90_73r_90_100.npz")); om = arb(float(z["x"][-1])); r = t["radius"]
    assert float(om - r) > 0
    P = 2 * arb.pi() / om; hi = 2 * arb.pi() / (om - r); lo = 2 * arb.pi() / (om + r); dP = up(max(float(hi - P), float(P - lo)))
    with open(delta_csv) as f: row = next(x for x in csv.DictReader(f) if x["D"] == "100.0")
    dec = arb(row["Delta"]); diff = up(abs(dec - P)); return om, P, dP, diff, row



# ------------------------------------------------------------------------------------------------------------------------ the center's fields and d Phi, my own float64
G_GRID = 768
RHO, EE = 1.0 / 25, 1.0 / 98
E1 = EE / (1 - EE)


def grid_of(A, L):
    """[p, mu + L] harmonic coefficients -> [p, theta] values on G_GRID points"""
    S = np.zeros((A.shape[0], G_GRID), complex); mu = np.arange(-L, L + 1); S[:, mu % G_GRID] = A; return np.fft.ifft(S, axis=-1) * G_GRID


def harm_of(f, Lout):
    """[..., theta] values -> harmonics -Lout..Lout on the last axis"""
    S = np.fft.fft(f, axis=-1) / G_GRID; mu = np.arange(-Lout, Lout + 1); return S[..., mu % G_GRID]


MU = np.fft.fftfreq(G_GRID, 1.0 / G_GRID)


def mults(om, NP):
    """B: 2 p/(2 p + i mu omega)/rho at the power p of its input (p >= 1) and its omega derivative; A: (1 + e (2 p + 1))/(2 p + 1 + i mu omega) and its derivative, p >= 0"""
    p = np.arange(NP)[:, None].astype(float); mu = MU[None, :]; d = 2 * p + 1j * mu * om
    with np.errstate(divide="ignore", invalid="ignore"):
        mB = np.where(p > 0, 2 * p / d / RHO, 0); dmB = np.where(p > 0, -2 * p * 1j * mu / d ** 2 / RHO, 0)
    dA = 2 * p + 1 + 1j * mu * om; mA = (1 + EE * (2 * p + 1)) / dA; dmA = -1j * mu * (1 + EE * (2 * p + 1)) / dA ** 2
    return mB, dmB, mA, dmA


def pmul(f, g, p):
    """the coefficient p of the product of two series in u, pointwise in theta: sum_q f[q] g[p - q]"""
    return np.einsum("...qg,qg->...g", f[..., :p + 1, :], g[p::-1][:p + 1])


def solve_fields(Y, om, NP):
    """c, Z, P, E, W = cY of the equations at e = 1/98, power by power from Y [p, theta] (scaled by rho^p) and omega; Z holds the powers below NP - 1"""
    mB = mults(om, NP + 1)[0]; c, Z, P, E, W = (np.zeros((NP, G_GRID), complex) for _ in range(5)); c[0] = 1
    for p in range(NP):
        if p: c[p] = RHO / (2 * p) * np.einsum("qg,qg->g", c[p - 1::-1][:p], E[:p])
        W[p] = np.einsum("qg,qg->g", Y[:p + 1], c[p::-1][:p + 1])
        if p: Z[p - 1] = np.fft.ifft(mB[p] * np.fft.fft(W[p]))
        P[p] = (np.einsum("qg,qg->g", Y[:p + 1], Y[p::-1][:p + 1]) + (EE * RHO * np.einsum("qg,qg->g", Z[:p], Z[p - 1::-1][:p]) if p else 0)) / 2
        T = RHO * np.einsum("qg,qg->g", E[:p], (P - E)[p - 1::-1][:p]) if p else 0
        E[p] = (P[p] + E1 * T) / (1 + E1 * (2 * p + 2))
    return c, Z, P, E, W


def residual_rows(Y, om, c, Z, NP):
    """the rows of F: Y - A((1 + e (2T + 1)) c Z) at the powers below NP - 1, in harmonics, and the gauge Y(0, 1) + Y(0, -1)"""
    mA = mults(om, NP)[2]; Gc = np.stack([np.einsum("qg,qg->g", c[:p + 1], Z[p::-1][:p + 1]) for p in range(NP - 1)])
    R = np.fft.fft(Y[:NP - 1], axis=-1) / G_GRID - mA[:NP - 1] * np.fft.fft(Gc, axis=-1) / G_GRID
    return R, (np.fft.fft(Y[0]) / G_GRID)[[1, -1]].sum()


def phi_rows(Y, om, NP, Lout):
    """the rows A((1 + e (2T + 1)) c Z) of the map at Y, omega (harmonics -Lout..Lout, powers < NP - 1)"""
    c, Z, P, E, W = solve_fields(Y, om, NP); mA = mults(om, NP)[2]; Gc = np.stack([np.einsum("qg,qg->g", c[:p + 1], Z[p::-1][:p + 1]) for p in range(NP - 1)])
    mu = np.arange(-Lout, Lout + 1); return (mA[:NP - 1] * np.fft.fft(Gc, axis=-1) / G_GRID)[:, mu % G_GRID]


def dphi_columns(fl, om, p0, nus, NP, Lout, omega_col=False):
    """d Phi (the map Y -> A((1 + e (2T + 1)) c Z), c and E from the equations) at the center on the unit vectors e^{i nu theta} u^{p0} (nu in nus), or on omega:
    the harmonics -Lout..Lout of the rows at the powers 0..NP - 2, as [batch, power, harmonic].  fl = (c, Z, P, E, W, Y) of the center on the grid (powers < NP).
    A power-p0 input reaches the rows from p0 - 1: Z = B(cY) lowers the power."""
    c, Z, P, E, W, Y = fl; mB, dmB, mA, dmA = mults(om, NP + 1); nb = 1 if omega_col else len(nus)
    th = np.exp(1j * np.outer(np.array(nus), 2 * np.pi * np.arange(G_GRID) / G_GRID)) if not omega_col else None
    dE, dP, dZ, dcI, dc = (np.zeros((nb, NP, G_GRID), complex) for _ in range(5)); out = np.zeros((nb, NP - 1, G_GRID), complex); Q = P - 2 * E
    for p in range(0 if omega_col else p0, NP):
        if p >= 1: dc[:, p] = np.einsum("bqg,qg->bg", dcI[:, 1:p + 1], c[p - 1::-1][:p])
        Gp = np.einsum("bqg,qg->bg", dc[:, :p + 1], Y[p::-1][:p + 1])
        if not omega_col and p >= p0: Gp = Gp + c[p - p0] * th
        if p >= 1:
            dZ[:, p - 1] = np.fft.ifft(mB[p] * np.fft.fft(Gp, axis=-1), axis=-1)
            if omega_col: dZ[:, p - 1] += np.fft.ifft(dmB[p] * np.fft.fft(W[p]), axis=-1)
        dP[:, p] = (Y[p - p0] * th if (not omega_col and p >= p0) else 0) + (EE * RHO * np.einsum("bqg,qg->bg", dZ[:, :p], Z[p - 1::-1][:p]) if p else 0)
        T = RHO * (np.einsum("bqg,qg->bg", dE[:, :p], Q[p - 1::-1][:p]) + np.einsum("bqg,qg->bg", dP[:, :p], E[p - 1::-1][:p])) if p else 0
        dE[:, p] = (dP[:, p] + E1 * T) / (1 + E1 * (2 * p + 2))
        if p + 1 < NP: dcI[:, p + 1] = RHO / (2 * (p + 1)) * dE[:, p]
        if p >= 1:
            q = p - 1; Vq = np.einsum("bqg,qg->bg", dc[:, :q + 1], Z[q::-1][:q + 1]) + np.einsum("bqg,qg->bg", dZ[:, :q + 1], c[q::-1][:q + 1]); Vq = mA[q] * np.fft.fft(Vq, axis=-1)
            if omega_col: Vq = Vq + dmA[q] * np.fft.fft(np.einsum("qg,qg->g", c[:q + 1], Z[q::-1][:q + 1]))[None, :]
            out[:, q] = np.fft.ifft(Vq, axis=-1)
    return harm_of(out, Lout)


def center_grid(raw, NP, L=160):
    """the center's fields from the enclosure pickle as float64 arrays on the grid, and omega"""
    o = _Pk(open(os.path.join(raw, "f90r.pkl"), "rb")).load(); assert o["center_sha256"] == SHA
    g = {k: grid_of(field(o[k])[:NP], L) for k in "YEcZPW"}; return (g["c"], g["Z"], g["P"], g["E"], g["W"], g["Y"]), o["omega"]


def check_fields(raw, NP=142):
    """the pickle's fields against my own recursion from Y and omega, F(center) in the weighted norm, and d Phi against a central difference of the recursion"""
    fl, om = center_grid(raw, NP); c, Z, P, E, W, Y = fl; mine = solve_fields(Y, om, NP); names = ("c", "Z", "P", "E", "W")
    diff = {n: float(np.abs(a[:NP - 1] - b[:NP - 1]).max()) for n, a, b in zip(names, mine, (c, Z, P, E, W))}
    R, gauge = residual_rows(Y, om, c, Z, NP); mu = np.fft.fftfreq(G_GRID, 1.0 / G_GRID).astype(int); pw = np.arange(NP - 1)[:, None]; wt = (1 + (pw + np.abs(mu)[None, :]) / 90.0) ** 2
    Fw = float(np.sqrt((np.abs(R * wt) ** 2).sum())); print("max |pickle - recursion| per field:", {k: f"{v:.2e}" for k, v in diff.items()}); print(f"||F(center)||_w on the powers < {NP - 1} (my arithmetic, float64): {Fw:.3e}; gauge {abs(gauge):.1e}")
    Lout, t, bad = 225, 1e-5, 0
    for p0, nu in ((0, 1), (7, -3), (40, 35), (90, 33), (91, 1), (60, 121)):
        h = np.zeros((NP, G_GRID), complex); h[p0] = np.exp(1j * nu * 2 * np.pi * np.arange(G_GRID) / G_GRID)
        fd = (phi_rows(Y + t * h, om, NP, Lout) - phi_rows(Y - t * h, om, NP, Lout)) / (2 * t); mine_c = dphi_columns(fl, om, p0, [nu], NP, Lout)[0]
        err = float(np.abs(fd - mine_c).max() / np.abs(mine_c).max()); ok = err < 1e-6; bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} d Phi column (power {p0}, harmonic {nu}): largest entry {np.abs(mine_c).max():.3g}, difference from the central difference {err:.2e}")
    fd = (phi_rows(Y, om + t, NP, Lout) - phi_rows(Y, om - t, NP, Lout)) / (2 * t); mine_c = dphi_columns(fl, om, 0, [0], NP, Lout, omega_col=True)[0]; err = float(np.abs(fd - mine_c).max() / np.abs(mine_c).max()); ok = err < 1e-6; bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} d Phi column of omega: largest entry {np.abs(mine_c).max():.3g}, difference {err:.2e}")
    diff["fd_bad"] = bad
    return diff, Fw


# ------------------------------------------------------------------------------------------------------------------------ the light cone of the zero
import pickle  # noqa: E402


class _Stub:
    pass


class _Pk(pickle.Unpickler):
    """reads the enclosure pickle of the center's fields without the producing program: a field is re, im (python ints, units of 2^-256) and e, its remainder in the norm
    sum |f| X^p e^(sigma |mu|)"""
    def find_class(self, module, name):
        return _Stub if name == "Fx" else super().find_class(module, name)


def field(f):
    sc = 2.0 ** -256
    return (np.array([[float(v) for v in row] for row in f.re]) + 1j * np.array([[float(v) for v in row] for row in f.im])) * sc


def center_norms(raw):
    o = _Pk(open(os.path.join(raw, "f90r.pkl"), "rb")).load(); L = o["L"]; assert o["center_sha256"] == SHA; mu = np.abs(np.arange(-L, L + 1))[None, :]; sg = o["SG"]
    infl = 1 + 1e-9; tail = 1 / (sg * math.e); out = {}
    for k in "YZEPc":
        A = field(o[k]); rem = o[k].e
        out["n" + k] = up(arb(float(np.abs(A).sum()) * infl) + rem); out["m" + k] = up(arb(float((np.abs(A) * mu).sum()) * infl) + tail * rem)
    return out, o, field(o["Y"]), L


def sums_w(J0=90, J=90, M=33, N0=40000):
    """S_B^2 = sum over the block (p <= J, odd |mu| <= M, both signs) and S_tot^2 = sum over all (p >= 0, odd mu) of w^-4, w = (1 + (p + |mu|)/J0)^2: arb, with the tail of S_tot^2
    from n = N0 + 1 by an integral (the summand (n + 1)(1 + n/J0)^-4 decreases for n >= 29)"""
    t = lambda n: (1 + arb(n) / J0) ** -4
    SB = arb(0)
    for p in range(J + 1):
        for m in range(1, M + 1, 2): SB += 2 * t(p + m)
    S = arb(0)
    for n in range(1, N0 + 1): S += 2 * ((n + 1) // 2) * t(n)
    t0 = 1 + arb(N0) / J0; tail = J0 * (J0 * t0 ** -2 / 2 - (J0 - 1) * t0 ** -3 / 3)
    return SB, up(S + tail)


def rows(n, rt, eps, rho=arb(1) / 25, e=arb(1) / 98):
    """the four rows at ||dY|| + |d omega| <= rt, ||dE|| <= eps (n: the center's norms): a, z, p, f(eps) (the image of the ball) and q(eps) (a Lipschitz constant of E -> Phi_x(E) on it)"""
    e1 = e / (1 - e); a = n["nc"] * ((rho * eps / 2).exp() - 1)
    z = (a * (n["nY"] + rt) + n["nc"] * rt) / rho + rt / (2 * rho) * (n["mc"] * n["nY"] + n["nc"] * n["mY"])
    p = (rt * (2 * n["nY"] + rt) + e * rho * z * (2 * n["nZ"] + z)) / 2
    f = p * (1 + e1 * rho * n["nE"]) + e1 * rho * eps * (n["nP"] + p + 2 * n["nE"]) + e1 * rho * eps ** 2
    Lc = (n["nc"] + a) * (rho / 2) * (rho * eps).exp(); Lz = Lc * (n["nY"] + rt) / rho; Lp = e * rho * (n["nZ"] + z) * Lz
    q = Lp + e1 * rho * ((n["nP"] + p + n["nE"] + eps) + (n["nE"] + eps) * (Lp + 1))
    return dict(a=up(a), z=up(z), p=up(p), f=up(f), q=up(q))


def cone_of(n, rt):
    """the least fixed point of eps -> f(eps), then a slightly larger eps with f(eps) <= eps and q < 1 checked in balls; returns eps, m = nc + a, e m^2"""
    eps = arb(0)
    for _ in range(200):
        nxt = rows(n, rt, eps)["f"]
        if abs(float(nxt - eps)) <= 1e-12 * float(nxt): break
        eps = nxt
        if eps > 5: return None
    eb = up(eps * (1 + arb(10) ** -6) + arb(10) ** -300); r = rows(n, rt, eb)
    if not (r["f"] < eb and r["q"] < 1): return None
    m = up(n["nc"] + r["a"]); return dict(eps=eb, a=r["a"], m=m, q=r["q"], cone=up(arb(1) / 98 * m * m))


def run_cone(raw, t):
    n, o, Y, L = center_norms(raw); SB, ST = sums_w(); SF = up((ST - SB.lower()).sqrt()); SBr = up(SB.sqrt()); lam, r = t["lam"], t["radius"]
    rt = up(r * (SBr ** 2 + 1).sqrt() + SF * r / lam)
    res = cone_of(n, rt); y01 = abs(Y[0, L + 1]); out = dict(n, SB=SBr, SF=SF, rt=rt, y01=y01)
    if res is None: return dict(out, ok=False)
    if MUT == "cone1.4": res = dict(res, m=up(1.4 * res["m"]), cone=up(arb(1) / 98 * (1.4 * res["m"]) ** 2))
    out.update(res); out["ok"] = bool(res["cone"] < arb(1) / 25 and y01 - float(rt) > 0)
    lo, hi = 1.0, 1e18   # the largest factor on the radius for which the rows still close
    for _ in range(80):
        mid = math.sqrt(lo * hi); rr = cone_of(n, up(rt * mid))
        if rr is not None and rr["cone"] < arb(1) / 25: lo = mid
        else: hi = mid
    out["kappa"] = lo
    return out

# ------------------------------------------------------------------------------------------------------------------------ the block's constants: lower bounds from my own columns
NO = 226                      # odd harmonics -225..225
NROW = 141                    # powers 0..140
J_, M_, J0_ = 90, 33, 90.0


def col_task(args):
    fl_args, om, p0, nus, work, tag = args
    fl = fl_args; out = dphi_columns(fl, om, p0, nus, NROW + 1, 225)[:, :, 0::2]       # odd harmonics (index 0 is mu = -225)
    np.save(os.path.join(work, f"{tag}_{p0}.npy"), out); return p0


def run_cols(raw, work, numax, procs=4):
    """writes the columns of d Phi: tag B (harmonics 1..33, powers 0..91), N (35..numax, powers 0..91) and the column of omega, as [column, power, odd harmonic]"""
    import multiprocessing as mp
    os.makedirs(work, exist_ok=True); fl, om = center_grid(raw, NROW + 1); tasks = []
    for p0 in range(92):
        tasks.append((fl, om, p0, list(range(1, M_ + 1, 2)), work, "B")); tasks.append((fl, om, p0, list(range(M_ + 2, numax + 1, 2)), work, "N"))
    om_col = dphi_columns(fl, om, 0, [0], NROW + 1, 225, omega_col=True)[:, :, 0::2]; np.save(os.path.join(work, "W.npy"), om_col)
    with mp.get_context("fork").Pool(procs) as pool:
        for k, _ in enumerate(pool.imap_unordered(col_task, tasks)):
            if k % 20 == 0: print(f"{k}/{len(tasks)} {time.strftime('%H:%M:%S', time.gmtime())}", flush=True)
    return 0


def weights_rows():
    p = np.repeat(np.arange(NROW), NO); mu = np.tile(np.arange(-225, 226, 2), NROW); return p, mu, (1 + (p + np.abs(mu)) / J0_) ** 2


def load_cols(work, tag, ncol):
    """[row = power * 226 + odd harmonic index, column = power-of-input * ncol + harmonic] of the positive columns"""
    A = np.empty((NROW * NO, 92 * ncol), complex)
    for p0 in range(92):
        c = np.load(os.path.join(work, f"{tag}_{p0}.npy")); A[:, p0 * ncol:(p0 + 1) * ncol] = c.reshape(ncol, NROW * NO).T
    return A


def sym_cols(A, rows, idx, sign):
    """the rows `rows` of the columns idx of both signs: the minus column is the conjugate of the plus column with the harmonics of the rows reflected"""
    return A[np.ix_(rows, idx)] if sign > 0 else np.conj(A[np.ix_(FLIP[rows], idx)])


FLIP = np.arange(NROW * NO).reshape(NROW, NO)[:, ::-1].ravel()


def top_eig_gram(chunks, n):
    from scipy.linalg import eigh
    Gm = np.zeros((n, n), complex)
    for C in chunks: Gm += C.conj().T @ C
    return float(np.sqrt(eigh(Gm, eigvals_only=True, subset_by_index=[n - 1, n - 1])[0]))


def run_bounds(raw, work, numax, theirs, t):
    p, mu, w = weights_rows(); blk = (p <= J_) & (np.abs(mu) <= M_); rb = np.nonzero(blk)[0]; rf = np.nonzero(~blk)[0]; n = len(rb); out = {}
    nB, nN = len(range(1, M_ + 1, 2)), len(range(M_ + 2, numax + 1, 2))
    VB = load_cols(work, "B", nB); VN = load_cols(work, "N", nN); Wc = np.load(os.path.join(work, "W.npy"))[0].reshape(-1)
    # the block: columns (p0 <= 90, nu = +-1..33) in the order of the block rows
    col_of = lambda pp, m: pp * nB + (abs(m) - 1) // 2; bp, bm = p[rb], mu[rb]; cols = np.array([col_of(a, b) for a, b in zip(bp, bm)]); sg = np.where(bm > 0, 1, -1)
    VBB = np.where(sg[None, :] > 0, VB[np.ix_(rb, cols)], np.conj(VB[np.ix_(FLIP[rb], cols)]))
    Mx = np.zeros((n + 1, n + 1), complex); Mx[:n, :n] = np.eye(n) - VBB; Mx[:n, n] = -Wc[rb]; Mx[n, np.nonzero((bp == 0) & (np.abs(bm) == 1))[0]] = 1
    wB = np.append(w[rb], 1.0); X = np.linalg.inv(Mx); sv = lambda A: float(np.linalg.svd(A, compute_uv=False)[0]); sc = wB[:, None] / wB[None, :]
    out["a_dag"] = sv(X * sc); out["a"] = sv((np.eye(n + 1) - X @ Mx) * sc); print(f"a_dag {out['a_dag']:.6e}   a (my own inverse) {out['a']:.3e}", flush=True)
    # b: the block rows of the columns outside the block (p0 <= 91, nu in N, and p0 = 91 with nu <= 33), both signs, through X'
    def outside_cols():
        for sign in (1, -1):
            for A, ncol, nus, p0s in ((VN, nN, range(M_ + 2, numax + 1, 2), range(92)), (VB, nB, range(1, M_ + 1, 2), [91])):
                for p0 in p0s:
                    for k, nu in enumerate(nus): yield A, p0 * ncol + k, sign, p0, nu
    cl = list(outside_cols()); wcols = np.array([(1 + (p0 + nu) / J0_) ** 2 for _, _, _, p0, nu in cl]); print(len(cl), "columns outside the block", flush=True)
    Mb = np.empty((n + 1, len(cl)), complex); Xr = (X * sc)[:, :n]
    for s0 in range(0, len(cl), 512):
        part = cl[s0:s0 + 512]; Vb = np.stack([sym_cols(A, rb, [i], sg_)[:, 0] for A, i, sg_, _, _ in part], axis=1) * w[rb][:, None]; Mb[:, s0:s0 + 512] = Xr @ Vb / wcols[None, s0:s0 + 512]
    from scipy.linalg import eigh
    out["b"] = float(np.sqrt(eigh(Mb @ Mb.conj().T, eigvals_only=True, subset_by_index=[n, n])[0])); del Mb; print(f"b {out['b']:.6f}", flush=True)
    # c: rows outside the block, the block's columns and omega
    blkcols = [(A, i, sg_) for (A, i, sg_) in ((VB, cols[k], sg[k]) for k in range(n))]
    def chunks_c():
        for r0 in range(0, len(rf), 1500):
            rr = rf[r0:r0 + 1500]; C = np.empty((len(rr), n + 1), complex)
            for k in range(n): C[:, k] = sym_cols(VB, rr, [cols[k]], sg[k])[:, 0] / wB[k]
            C[:, n] = Wc[rr]; yield C * w[rr][:, None]
    out["c"] = top_eig_gram(chunks_c(), n + 1); print(f"c {out['c']:.6f}", flush=True)
    def chunks_d():
        for r0 in range(0, len(rf), 1500):
            rr = rf[r0:r0 + 1500]; C = np.empty((len(rr), len(cl)), complex)
            for k, (A, i, sg_, _, _) in enumerate(cl): C[:, k] = sym_cols(A, rr, [i], sg_)[:, 0] / wcols[k]
            yield C * w[rr][:, None]
    out["d"] = top_eig_gram(chunks_d(), len(cl)); print(f"d {out['d']:.6f}", flush=True)
    return out


def lower_checks(o, t):
    """each lower bound against the bound the join used for the same section: a (X' of my own, so a_dag is compared to the program's instead), b_N, the block's columns in the rows outside (c, without the tails beyond the box), d_N (without the tails)"""
    if MUT == "col": o = dict(o, b=1.2 * o["b"])
    rows = []
    for name, low, bound in (("a", o["a"], t["a"]), ("b_N", o["b"], t["bN"]), ("c", o["c"], t["c_sec"]), ("d_N", o["d"], t["d_sec"])):
        rows.append((name, low, float(bound), low <= float(bound)))
    return rows


def run_all(raw):
    out = KW.get("csv"); t, theirs = run_join(raw); ok = t["ok"] and agrees(t, theirs); rows = []
    for k in KEYS:
        if k in t: rows.append(("join", k, float(t[k]), theirs[k], "equal to 1e-6" if k in ("a", "b", "a_dag", "c", "d", "xf", "rest") else "see TOL"))
    c = run_cone(raw, t); ok &= c["ok"]
    for k in ("nc", "SB", "SF", "rt", "eps", "a", "q", "m", "cone", "y01", "kappa"): rows.append(("cone", k, float(c[k]), "", "e m^2 < 0.04, |Y(0,1)| > rt" if k in ("cone", "y01") else ""))
    om, P, dP, diff, row = run_period(raw, POS[2], t); ok &= bool(diff <= dP)
    rows += [("period", "2pi/omega", P.str(20, radius=False), row["Delta"][:25], f"error {float(dP):.4e}, difference {float(diff):.3e}")]
    if "lower" in KW:
        o = json.load(open(KW["lower"])); lc = lower_checks(o, t)
        rows.append(("block", "a_dag mine", o["a_dag"], float(t["a_dag"]), "relative difference %.2e" % (o["a_dag"] / float(t["a_dag"]) - 1)))
        for name, low, bound, good in lc:
            ok &= good; rows.append(("block", name + " lower bound", low, bound, f"below its bound by the factor {bound / low:.4g}" if good else "ABOVE ITS BOUND"))
    if out:
        with open(out, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n"); w.writerow(["check", "quantity", "mine", "reference", "note"])
            for r in rows: w.writerow([r[0], r[1], r[2] if isinstance(r[2], str) else repr(r[2]), r[3] if isinstance(r[3], str) else repr(r[3]), r[4]])
    for r in rows: print(*r, sep="  ")
    return 0 if ok else 1


def l1_of(f, drop=0):
    """sum of |coefficients| of a [power, theta] array (the norm with rho^p already in the coefficients)"""
    return float(np.abs(np.fft.fft(f, axis=-1) / G_GRID).sum())


def run_planted(raw, t, trials=6, seed=1):
    """the four rows against the equations themselves: the center's Y and omega moved by dY, d omega with ||dY||_1 + |d omega| = rt, the fields c, Z, P, E made by my own recursion
    (float64, powers < 142, so every norm is a lower bound of the true one), and the actual change of c, Z, P, E against the rows' bounds at the same rt"""
    n, o, Y0, L = center_norms(raw); fl, om = center_grid(raw, NROW + 1); c0, Z0, P0, E0, W0, Yg = fl; rng = np.random.default_rng(seed); worst = {}; scale = 0.01 if MUT == "rows" else 1.0
    for rt in (1e-10, 1e-7, 1e-4, 1e-2):
        r = rows(n, up(arb(rt)), cone_of(n, up(arb(rt)))["eps"]); bound = dict(c=float(r["a"]), Z=float(r["z"]), P=float(r["p"]), E=float(cone_of(n, up(arb(rt)))["eps"]))
        for tr in range(trials):
            dY = np.zeros_like(Yg)
            if tr == 0: dY[0] = np.exp(1j * 2 * np.pi * np.arange(G_GRID) / G_GRID) + np.exp(-1j * 2 * np.pi * np.arange(G_GRID) / G_GRID)
            elif tr == 1: dY[3] = np.exp(3j * 2 * np.pi * np.arange(G_GRID) / G_GRID) + np.exp(-3j * 2 * np.pi * np.arange(G_GRID) / G_GRID)
            elif tr == 2: pass
            else:
                S = np.zeros((NROW + 1, G_GRID), complex); mu = np.arange(-41, 42, 2); S[:60, mu % G_GRID] = rng.standard_normal((60, len(mu))) + 1j * rng.standard_normal((60, len(mu))); dY = np.fft.ifft(S, axis=-1) * G_GRID
            l1 = l1_of(dY); share = 0.0 if tr == 2 else (1.0 if tr == 5 else 0.5)
            if tr == 2: dom = rt
            else: dY *= rt * (1 - share) / l1 if l1 > 0 else 0; dom = rt * share
            c, Z, P, E, W = solve_fields(Yg + dY, om + dom, NROW + 1)
            got = dict(c=l1_of(c - c0), Z=l1_of(Z[:NROW - 1] - Z0[:NROW - 1]), P=l1_of(P - P0), E=l1_of(E - E0))
            for k in got: worst[(rt, k)] = max(worst.get((rt, k), 0), got[k] / (scale * bound[k]))
    bad = 0
    for rt in (1e-10, 1e-7, 1e-4, 1e-2):
        line = "  ".join(f"{k} {worst[(rt, k)]:.3f}" for k in "cZPE"); ok = all(worst[(rt, k)] < 1 for k in "cZPE"); bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} rt {rt:g}: actual change / bound  {line}")
    return 1 if bad else 0


def main():
    ctx.prec = 200
    if len(POS) < 2: print(__doc__); return 2
    cmd, raw = POS[0], POS[1]
    if cmd == "join":
        t, theirs = run_join(raw); show(t, theirs); same = agrees(t, theirs); return 0 if t["ok"] and same else 1
    if cmd == "cols":
        return run_cols(raw, POS[2], int(KW.get("numax", 83)), int(KW.get("procs", 4)))
    if cmd == "bounds":
        t, theirs = run_join(raw); o = run_bounds(raw, POS[2], int(KW.get("numax", 83)), theirs, t); print(json.dumps(o))
        if "out" in KW: json.dump(o, open(KW["out"], "w"))
        return 0
    if cmd == "planted":
        t, _ = run_join(raw); return run_planted(raw, t)
    if cmd == "all":
        return run_all(raw)
    if cmd == "fields":
        d, Fw = check_fields(raw); return 0 if max(v for k, v in d.items() if k != "fd_bad") < 1e-12 and Fw < 1e-13 and not d["fd_bad"] else 1
    if cmd == "period":
        t, _ = run_join(raw); om, P, dP, diff, row = run_period(raw, POS[2], t)
        print(f"omega {float(om)!r}; 2 pi/omega {P.str(25, radius=False)}; |d omega| <= {float(t['radius']):.4e} moves it by at most {float(dP):.4e}")
        print(f"delta_all.csv D 100.0 ({row['kind']}, M {row['M']}, err {row['err']}): {row['Delta'][:40]}; |difference| {float(diff):.3e} ({float(diff / dP):.3f} of the error)")
        return 0 if diff <= dP else 1
    if cmd == "cone":
        t, _ = run_join(raw); c = run_cone(raw, t)
        for k in ("nY", "nZ", "nE", "nP", "nc", "mY", "mc", "SB", "SF", "rt", "eps", "a", "q", "m", "cone", "y01", "kappa"):
            if k in c: print(f"{k:6s}{float(c[k]):.8g}")
        print(f"e m^2 {float(c['cone']):.6g} against rho 0.04; |Y(0,1)| {c['y01']:.6g}; the radius could be {c['kappa']:.3g} times larger" if "cone" in c else "the rows do not close")
        return 0 if c["ok"] and t["ok"] else 1
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main())
