#!/usr/bin/env python3
"""mode_second.py: the growing modes at D = infinity from the eigenvalues of a linear operator (#361, proof/A_all_modes_second.md).

Written without reading mode_cert.py.  The modes e^(lambda tau) (h, k) of the first echoing solution are the eigenvectors of

    lambda h = -(2j+1+i mu w) h + G I(Y h) + c k,
    lambda k = -(2j+2+i mu w) k + (2(j+1)/rho) [W I(Y h) + c h]_(j+1),       I f = 1/2 int_0^u f,

with the fields c, W = cY, Z = B(W), G = cZ of the center, in the scaled coefficients f[j, mu] = f_(j,mu) rho^j.  lambda enters once.
Eliminating k gives 1 - K(lambda) of A_all_modes.md section 1, and the multiplicities agree (Schur complement).

    mode_second.py CENTER.json check                          the fields, the closed forms of the modes 0, 1, 2, K(lambda)
    mode_second.py CENTER.json spectrum --J=40 --M=21         eigenvalues of the block j <= J, odd |mu| <= M, in the strip
    mode_second.py CENTER.json quotient --J=40 --M=21         resolvent of the block with the modes Re > --cut split off
    mode_second.py CENTER.json resolvent --J=20 --M=11            the resolvent of the whole block on the line, for three scalings of k
    mode_second.py CENTER.json tail     --J=80                 the numerical abscissa of the part of the scaled operator beyond power J0 (the margin of the far part)
    mode_second.py CENTER.json blocks   --J=80                 the blocks that couple the head j <= J0 to the tail in the monodromy cut at J
    mode_second.py CENTER.json floquet  --J=52 --N=48 --K=36  monodromy over one period in theta (no mu cut, no images), its error bound, and the
                                      quotient by the three exact modes bounded in a weighted norm; needs the 80-bit np.longdouble of x86
                                      (--ld=0 uses float64 and a rounding bound about 1e3 times larger); about 10 minutes at J = 52
    options: --line=-0.1 (the line Re lambda = line), --claim=3, --out=DIR (json results), --mutate=NAME, --NU=70 (theta harmonics kept),
             --cond=N (spectrum: for every eigenvalue on or right of the line and the N next ones, the condition number |l||r|/|l.r| by two-sided inverse
             iteration, the residual |L v - lambda v| / |v| in the scaled block, and the residual of the eigenvector put into the operator on the fields'
             whole grid, which holds what the cut at J and M leaves out; also the centre file's sha256 in the json),
             --tj=T (spectrum: the further similarity (h_j, k_j) -> T^-j (h_j, k_j), that is the coefficients taken at the radius rho/T. The eigenvalues
             are unchanged in exact arithmetic; the condition numbers, and so float64's error, are not. The second solution needs T = 0.7),
             --plant=Z (spectrum only, such as 0.5+1j: a control. The eigenvalue furthest to the right is moved to Z by a rank-one change, and Z must be found),
             --direct (the fields' products by direct convolution in place of FFT. Solution 3 needs it: its errors fall about tenfold),
             --prec=dd (spectrum only: the block's entries, residuals and solves in double-double, each eigenvalue with Re >= -1.5 refined; see mode_dd.py),
             --ulp=SEED (every coefficient of the fields Y, c, W, Z, G moved by one unit in the last place, signs from SEED: does a result
             depend on one rounding),
             --eps=1.3e-14 (the size of the error of Y, in the norm of A_all.md section 2, that the data term allows), --rho_p=0.9
    mutations (each must make the command exit 1): omega (center's omega + 1e-3), scale (G * (1 + 1e-3)), drop (no c h in
    the k equation), line (the line at Re lambda = 0.5, with the claim 3 kept), plant (with --plant: the rank-one change left out).
Exit 0 if the checks of the command pass, 1 if one fails.  The Hill commands (spectrum, quotient, resolvent, tail, blocks) are float64: numerical evidence.
`floquet` bounds its own numerics and is a certificate for the model system of the center only, conditional on the items of section 7 of the note."""
import hashlib
import json
import sys
import time

import numpy as np
from scipy.signal import fftconvolve

kw = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
mutate = kw.get("mutate", "")
JF, MF = int(kw.get("Jf", 130)), int(kw.get("Mf", 215))      # the fields are kept for j <= JF, |mu| <= MF
LINE = float(kw.get("line", 0.5 if mutate == "line" else -0.1))
CLAIM = int(kw.get("claim", 3))


def load(path):
    d = json.load(open(path)); rho = 41 / 1024 if d["rho"] == "41/1024" else eval(d["rho"]); om = float(d["omega"])
    if mutate == "omega": om += 1e-3
    Y = np.zeros((JF + 1, 2 * MF + 1), complex)
    for r in d["Y"]:
        if r[0] <= JF: Y[r[0], r[1] + MF] = complex(r[2] + r[4], r[3] + r[5])      # double-double: high part + low part
    return rho, om, Y


def mul2(a, b):
    """product of two fields (j, mu) arrays, kept on the same grid. By FFT, or with --direct row by row: the FFT's error is a fraction of the largest entry,
    so it swamps the small ones, which the block's scaling then raises"""
    if "direct" not in kw: return fftconvolve(a, b)[:JF + 1, MF:3 * MF + 1]
    out = np.zeros_like(a)
    for i in range(JF + 1):
        if a[i].any():
            for j in range(JF + 1 - i): out[i + j] += np.convolve(a[i], b[j])[MF:3 * MF + 1]
    return out


def fields(rho, om, Y):
    """c = exp(1/4 int Y^2) from 2 j c_j = rho sum_m E_(m-1) c_(j-m), E = Y^2/2; W = cY; Z = B W; G = cZ"""
    E = 0.5 * mul2(Y, Y); c = np.zeros_like(Y); c[0, MF] = 1
    for j in range(1, JF + 1):
        acc = np.zeros(2 * MF + 1, complex)
        for m in range(1, j + 1): acc += np.convolve(E[m - 1], c[j - m])[MF:3 * MF + 1]
        c[j] = rho * acc / (2 * j)
    W = mul2(c, Y); mus = np.arange(-MF, MF + 1); Z = np.zeros_like(Y)
    for j in range(JF): Z[j] = (2 * (j + 1) / rho) / (2 * j + 2 + 1j * mus * om) * W[j + 1]
    G = mul2(c, Z)
    if mutate == "scale": G = G * (1 + 1e-3)
    return dict(Y=Y, c=c, W=W, Z=Z, G=G, om=om, rho=rho)


def fld(path):
    F = fields(*load(path))
    if "ulp" in kw:
        rng = np.random.default_rng(int(kw["ulp"]))
        for k in ("Y", "c", "W", "Z", "G"): F[k] = F[k] * (1 + 2.0 ** -52 * rng.choice([-1.0, 1.0], size=F[k].shape))
    return F


# ---- the operator on arrays (used for the checks: no matrices) --------------------------------------------------------------

def Iop(f, rho):
    out = np.zeros_like(f); out[1:] = (rho / (2 * np.arange(1, JF + 1)))[:, None] * f[:-1]; return out


def apply_L(F, h, k, lam):
    """lam h - L(h, k) as two arrays, on the fields' grid"""
    om, rho = F["om"], F["rho"]; jj = np.arange(JF + 1)[:, None]; mu = np.arange(-MF, MF + 1)[None, :]
    IY = Iop(mul2(F["Y"], h), rho)
    ch = mul2(F["c"], h) * (0 if mutate == "drop" else 1)
    Q = mul2(F["W"], IY) + ch
    Kd = np.zeros_like(h); Kd[:-1] = (2 * (jj[:-1] + 1) / rho) * Q[1:]
    Rh = (lam + 2 * jj + 1 + 1j * mu * om) * h - mul2(F["G"], IY) - mul2(F["c"], k)
    Rk = (lam + 2 * jj + 2 + 1j * mu * om) * k - Kd
    return Rh, Rk


def K_apply(F, h, lam):
    """K(lam) h = A (G I(Yh) + c B_lam (W I(Yh) + c h)), straight from the definition in A_all_modes.md section 1"""
    om, rho = F["om"], F["rho"]; jj = np.arange(JF + 1)[:, None]; mu = np.arange(-MF, MF + 1)[None, :]
    IY = Iop(mul2(F["Y"], h), rho); Q = mul2(F["W"], IY) + mul2(F["c"], h)
    k = np.zeros_like(h); k[:-1] = (2 * (jj[:-1] + 1) / rho) / (2 * jj[:-1] + 2 + lam + 1j * mu * om) * Q[1:]
    return (mul2(F["G"], IY) + mul2(F["c"], k)) / (2 * jj + 1 + lam + 1j * mu * om)


def closed_forms(F):
    """exact eigenvectors: 0 (shift of theta), 1 (shift of t), 2 (shift of r^2, with the time change that keeps c(0) = 1)"""
    om, rho = F["om"], F["rho"]; jj = np.arange(JF + 1)[:, None]; mu = np.arange(-MF, MF + 1)[None, :]; Y, Z, G, W = F["Y"], F["Z"], F["G"], F["W"]
    r0 = (1j * mu * om * Y, 1j * mu * om * Z)
    r1 = (G, (2 + 2 * jj + 1j * mu * om) * Z)
    nu = np.arange(-MF, MF + 1); y0sq = np.convolve(Y[0], Y[0])[MF:3 * MF + 1]; zeta = y0sq / (1 + 1j * nu * om)     # (1 + w d_theta) zeta = Y_0^2
    def dth(f): return np.array([np.convolve(zeta, f[j])[MF:3 * MF + 1] for j in range(f.shape[0])])
    def du(f): out = np.zeros_like(f); out[:-1] = ((jj[:-1] + 1) / rho) * f[1:]; return out
    r2 = (du(Y) - 0.25 * dth(G), du(Z) - 0.5 * dth(du(W)))
    return {0: r0, 1: r1, 2: r2}


# ---- the operator as a dense matrix on the block j <= J, odd |mu| <= M -------------------------------------------------------

def getf(f, dj, dmu):
    ok = (dj >= 0) & (dj <= JF) & (np.abs(dmu) <= MF); out = np.zeros(dj.shape, complex); out[ok] = f[dj[ok], dmu[ok] + MF]; return out


def mulmat(f, Jo, muo, Ji, mui):
    jo, mo = [a.ravel() for a in np.meshgrid(np.arange(Jo + 1), muo, indexing="ij")]; ji, mi = [a.ravel() for a in np.meshgrid(np.arange(Ji + 1), mui, indexing="ij")]
    return getf(f, jo[:, None] - ji[None, :], mo[:, None] - mi[None, :])


def build_L(F, J, M, ymax=71):
    om, rho = F["om"], F["rho"]; mu_o = np.arange(-M, M + 1, 2); n = len(mu_o); Mi = M + ymax; mu_e = np.arange(-Mi, Mi + 1, 2); ne = len(mu_e)
    YMa = mulmat(F["Y"], J, mu_e, J, mu_o)                                     # (Y h) at powers 0..J, from h at powers 0..J
    IYa = np.zeros(((J + 2) * ne, (J + 1) * n), complex)
    for j in range(J + 1): IYa[(j + 1) * ne:(j + 2) * ne] = YMa[j * ne:(j + 1) * ne] * (rho / (2 * (j + 1)))
    A1 = mulmat(F["G"], J, mu_o, J + 1, mu_e) @ IYa
    Q = mulmat(F["W"], J + 1, mu_o, J + 1, mu_e) @ IYa + (0 if mutate == "drop" else 1) * mulmat(F["c"], J + 1, mu_o, J, mu_o)
    jr = np.repeat(np.arange(J + 1), n); Qs = (2 * (jr + 1) / rho)[:, None] * Q[n:]
    D1 = 2 * jr + 1 + 1j * np.tile(mu_o, J + 1) * om; N = (J + 1) * n
    L = np.zeros((2 * N, 2 * N), complex)
    L[:N, :N] = A1 - np.diag(D1); L[:N, N:] = mulmat(F["c"], J, mu_o, J, mu_o); L[N:, :N] = Qs; L[N:, N:] = -np.diag(D1 + 1)
    return L, jr, np.tile(mu_o, J + 1)


def lam_nu(F, J, NU):
    """the operator in theta: Lam[r, c, j, j', nu] = coefficient of exp(i nu theta) in the entry (type r, power j) <- (type c, power j'), without the diagonal.
    types 0 = h, 1 = k.  Written from the equations, with no matrices of the (j, mu) space, so build_L is checked against it."""
    rho = F["rho"]; Lam = np.zeros((2, 2, J + 1, J + 1, 2 * NU + 1), complex); sl = slice(MF - NU, MF + NU + 1)
    def prod(f, g, a, b): return np.convolve(f[a], g[b])[MF - NU + MF:MF + NU + MF + 1]               # (f_a * g_b)(nu), |nu| <= NU
    GY = np.array([[prod(F["G"], F["Y"], a, b) for b in range(J + 1)] for a in range(J + 1)])
    WY = np.array([[prod(F["W"], F["Y"], a, b) for b in range(J + 1)] for a in range(J + 1)])
    for j in range(J + 1):
        for jp in range(j + 1):
            Lam[0, 1, j, jp] = F["c"][j - jp, sl]                                                       # c k
        for jp in range(j):                                                                             # G I(Y h)
            d = j - 1 - jp
            for a in range(d + 1): Lam[0, 0, j, jp] += rho / (2 * (j - a)) * GY[a, d - a]
        for jp in range(j + 2):                                                                         # (2(j+1)/rho) [W I(Y h) + c h]_(j+1)
            if jp <= J and mutate != "drop": Lam[1, 0, j, jp] += F["c"][j + 1 - jp, sl] * (2 * (j + 1) / rho)
            for a in range(j + 1):
                b = j - jp - a
                if b >= 0 and jp <= J: Lam[1, 0, j, jp] += (2 * (j + 1) / rho) * rho / (2 * (j + 1 - a)) * WY[a, b]
    return Lam


def hill(Lam, om, J, M):
    """the block matrix from Lam: entry ((r, j, mu), (c, j', mu')) = Lam[r, c, j, j', mu - mu'] - diagonal"""
    NU = (Lam.shape[-1] - 1) // 2; mu = np.arange(-M, M + 1, 2); n = len(mu); N = (J + 1) * n
    nu = mu[:, None] - mu[None, :]; assert np.abs(nu).max() <= NU
    L = np.zeros((2 * N, 2 * N), complex)
    for r in range(2):
        for c in range(2):
            blk = Lam[r, c][:, :, nu + NU]                                                              # (J+1, J+1, n, n)
            L[r * N:(r + 1) * N, c * N:(c + 1) * N] = blk.transpose(0, 2, 1, 3).reshape(N, N)
    jr = np.repeat(np.arange(J + 1), n); D = 2 * jr + 1 + 1j * np.tile(mu, J + 1) * om
    L[:N, :N] -= np.diag(D); L[N:, N:] -= np.diag(D + 1); return L, jr, np.tile(mu, J + 1)


def scaling(L, J, M, rho, alpha=0.5):
    """the similarity k -> k / s with s_j = (2(j+1)/rho)^alpha: the two couplings become about equal"""
    n = M + 1; N = (J + 1) * n; jr = np.repeat(np.arange(J + 1), n)
    s = np.concatenate([np.ones(N), (2 * (jr + 1) / rho) ** alpha]); return (L * s[None, :]) / s[:, None], s


def strip_eigs(ev, om, line):
    s = ev[(np.abs(ev.imag) <= om * (1 + 1e-9)) & (ev.real >= line - 3)]; return s[np.argsort(-s.real)]


def say(*a): print(*a, flush=True)


def finish(ok, name, res):
    out = kw.get("out")
    if out:
        json.dump(res, open(f"{out}/{name}{('_' + mutate) if mutate else ''}.json", "w"), indent=1, default=lambda x: complex(x).__repr__() if np.iscomplexobj(x) else float(x))
    say(("PASS " if ok else "FAIL ") + name + (f" (mutation {mutate})" if mutate else "")); return 0 if ok else 1


# ---- commands ----------------------------------------------------------------------------------------------------------------

def cmd_check(F):
    res = {}; ok = True; jj = np.arange(JF + 1)[:, None]; mu = np.arange(-MF, MF + 1)[None, :]; om = F["om"]
    r = np.abs((2 * jj + 1 + 1j * mu * om) * F["Y"] - F["G"])[:100, MF - 150:MF + 151].max(); res["center_residual"] = r
    say(f"center: max |(2j+1+i mu w) Y - c Z| for j < 100, |mu| <= 150: {r:.3e}"); ok &= r < 1e-11
    sel = slice(0, 90); cols = slice(MF - 120, MF + 121); cf = closed_forms(F)
    for i, (h, k) in cf.items():
        Rh, Rk = apply_L(F, h, k, float(i)); sc = max(np.abs(h[sel, cols]).max(), np.abs(k[sel, cols]).max())
        e = max(np.abs(Rh[sel, cols]).max(), np.abs(Rk[sel, cols]).max()) / sc; res[f"closed_form_{i}"] = e
        say(f"mode {i}: closed-form eigenvector, relative residual of lambda h - L(h, k) for j < 90, |mu| <= 120: {e:.3e}"); ok &= e < 1e-9
    h0 = cf[0][0]; Kh = K_apply(F, h0, 0.37); c0 = np.abs(h0 - Kh)[sel, cols].max() / np.abs(h0[sel, cols]).max(); res["control_off_eigenvalue"] = c0
    say(f"control: h of mode 0 at lambda = 0.37: |h - K h| / |h| = {c0:.3e} (must be large)"); ok &= c0 > 1e-3
    for i, (h, k) in cf.items():
        d = np.abs(h - K_apply(F, h, float(i)))[sel, cols].max() / np.abs(h[sel, cols]).max(); res[f"K_mode_{i}"] = d
        say(f"mode {i}: |h - K(lambda) h| / |h| = {d:.3e}"); ok &= d < 1e-9
    rng = np.random.default_rng(1); worst = 0
    for t in range(3):                                                       # lambda enters once in L, twice in K: the Schur complement identity
        lam = complex(rng.uniform(-0.1, 3), rng.uniform(-om, om)); h = np.zeros_like(F["Y"]); m = 9
        for j in range(8):
            for q in range(-m, m + 1, 2): h[j, MF + q] = complex(*rng.normal(size=2))
        jv = np.arange(JF + 1)[:, None]
        IY = Iop(mul2(F["Y"], h), F["rho"]); Q = mul2(F["W"], IY) + mul2(F["c"], h); k = np.zeros_like(h)
        k[:-1] = (2 * (jv[:-1] + 1) / F["rho"]) / (2 * jv[:-1] + 2 + lam + 1j * mu * om) * Q[1:]
        Rh, Rk = apply_L(F, h, k, lam); lhs = Rh; rhs = (lam + 2 * jv + 1 + 1j * mu * om) * (h - K_apply(F, h, lam))
        worst = max(worst, np.abs(lhs - rhs)[:60, cols].max() / np.abs(rhs[:60, cols]).max())
    res["schur_identity"] = worst; say(f"random lambda: |(lambda - L)(h, B h)_h - (lambda + D1)(1 - K(lambda)) h| / size = {worst:.3e}"); ok &= worst < 1e-9
    J, M = 20, 11; L1 = build_L(F, J, M)[0]; Lam = lam_nu(F, J, 2 * M + 4); L2 = hill(Lam, om, J, M)[0]
    d = np.abs(L1 - L2).max() / np.abs(L1).max(); res["two_builds"] = d; say(f"the block (20, 11) built by matrices and by the theta-form agree: {d:.3e}"); ok &= d < 1e-12
    return finish(ok, "check", res)


def eigen_data(F, Ls, s, J, M, z):
    """condition number |l||r|/|l.r| (scaled l2) and residuals of the eigenvalue z of the scaled block Ls, by two-sided inverse iteration"""
    import scipy.linalg as sl
    n = len(Ls); A = Ls - z * np.eye(n); lu = sl.lu_factor(A, overwrite_a=True); del A
    rng = np.random.default_rng(2); r = rng.normal(size=n) + 1j * rng.normal(size=n); l = rng.normal(size=n) + 1j * rng.normal(size=n)
    for _ in range(3):
        r = sl.lu_solve(lu, r); r /= np.linalg.norm(r); l = sl.lu_solve(lu, l, trans=2); l /= np.linalg.norm(l)
    cond = float(1 / abs(l.conj() @ r)); d = float(kw.get("tj", 1)) ** np.tile(np.repeat(np.arange(J + 1), M + 1), 2)
    cond_rho = float(np.linalg.norm(l / d) * np.linalg.norm(r * d) / abs(l.conj() @ r)); res_block = float(np.linalg.norm(Ls @ r - z * r))
    mu = np.arange(-M, M + 1, 2); N = (J + 1) * len(mu); v = s * r                                  # back to (h, k) at the centre's rho
    h = np.zeros_like(F["Y"]); k = np.zeros_like(F["Y"]); h[:J + 1, MF + mu] = v[:N].reshape(J + 1, -1); k[:J + 1, MF + mu] = v[N:].reshape(J + 1, -1)
    Rh, Rk = apply_L(F, h, k, z); w = np.sqrt(2 * (np.arange(JF + 1) + 1) / F["rho"])[:, None]
    res_grid = float(np.sqrt(np.linalg.norm(Rh) ** 2 + np.linalg.norm(Rk / w) ** 2) / np.sqrt(np.linalg.norm(h) ** 2 + np.linalg.norm(k / w) ** 2))
    return dict(re=float(z.real), im=float(z.imag), cond=cond, cond_rho=cond_rho, res_block=res_block, res_grid=res_grid)


def plant(Ls, om, z, above, J, M):
    """the block with its eigenvalue furthest to the right, lam, moved to z by the rank-one change (z - lam) r r^H (r the unit right eigenvector, which leaves
    every other eigenvalue where it was in exact arithmetic): z must be found to 1e-4 where nothing was, and the count stay. How far the others move is printed
    and not judged: it is float64's error of the ill-conditioned ones. (Moving an eigenvalue from left of the line fails on solution 3: theirs are not resolved.)"""
    import scipy.linalg as sl
    lam = complex(above[0]); n = len(Ls); lu = sl.lu_factor(Ls - lam * np.eye(n), overwrite_a=True); rng = np.random.default_rng(3); r = rng.normal(size=n) + 1j * rng.normal(size=n)
    for _ in range(3): r = sl.lu_solve(lu, r); r /= np.linalg.norm(r)
    del lu; Ls += (0 if mutate == "plant" else z - lam) * np.outer(r, r.conj())
    now = [x for x in strip_eigs(np.linalg.eigvals(Ls), om, LINE) if x.real >= LINE]
    near = lambda x, xs: min((abs(x - y) for y in xs), default=float("inf"))
    found = near(z, now); was = near(z, above); kept = max((near(a, now) for a in above[1:]), default=0.0)
    say(f"planted {z.real:+.4f}{z.imag:+.4f}i in place of {lam.real:+.6f}{lam.imag:+.6f}i: found within {found:.1e} (before: nearest {was:.2f}); count {len(above)} -> {len(now)}; the others moved by {kept:.1e} at most")
    res = dict(J=J, M=M, planted=z, moved=lam, found=found, count_before=len(above), count_after=len(now), kept=kept)
    return finish(found < 1e-4 and was > 0.1 and len(now) == len(above), f"plant_J{J}_M{M}", res)


def cmd_spectrum(F):
    J, M = int(kw.get("J", 40)), int(kw.get("M", 21)); om, rho = F["om"], F["rho"]; t = time.time()
    Lam = lam_nu(F, J, 2 * M + 4); L, jr, mu = hill(Lam, om, J, M); n = len(L); say(f"block J={J} M={M}: n = {n}, built in {time.time() - t:.0f} s"); t = time.time()
    Ls, s = scaling(L, J, M, rho); del L
    if "tj" in kw:
        d = float(kw["tj"]) ** np.tile(np.repeat(np.arange(J + 1), M + 1), 2); Ls *= d[None, :]; Ls /= d[:, None]; s = s * d
    ev = np.linalg.eigvals(Ls); say(f"eigvals in {time.time() - t:.0f} s")
    se = strip_eigs(ev, om, LINE); res = dict(J=J, M=M, n=n, omega=om, line=LINE, direct="direct" in kw)
    if "tj" in kw: res["tj"] = float(kw["tj"])
    find = [se[np.argmin(np.abs(se - z))] for z in (0, 1, 2)]; res["sel"] = [complex(z) for z in find]; err = [abs(z - i) for i, z in enumerate(find)]
    say("modes 0, 1, 2 found at", ", ".join(f"{z.real:.12f}{z.imag:+.2e}i" for z in find), " errors", ", ".join(f"{e:.1e}" for e in err))
    above = [z for z in se if z.real >= LINE]; rest = [z for z in se if z.real < LINE]; res["count"] = len(above); res["above"] = [complex(z) for z in above]; res["strip"] = [complex(z) for z in se if z.real >= -1.5]
    say(f"eigenvalues in the strip |Im| <= {om:.6f} with Re >= {LINE}: {len(above)} (claim {CLAIM})")
    if "plant" in kw: return plant(Ls, om, complex(kw["plant"]), above, J, M)
    nxt = rest[0] if rest else None; res["next"] = complex(nxt) if nxt is not None else None
    say("next eigenvalues:", ", ".join(f"{z.real:.6f}{z.imag:+.6f}i" for z in rest[:6]))
    margin = LINE - nxt.real if nxt is not None else float("inf"); res["margin"] = margin; say(f"margin of the next one to the line: {margin:.4f}")
    tol = float(kw.get("tol", 1e-6)); ok = all(e < tol for e in err) and len(above) == CLAIM and margin > 0.5
    if "vec" in kw:                                                                           # eigenvalue condition numbers: |l||r| / |l.r|
        import scipy.linalg as sl
        w, vl, vr = sl.eig(Ls, left=True, right=True); cond = []
        for z in (0, 1, 2):
            i = np.argmin(np.abs(w - z)); cond.append(np.linalg.norm(vl[:, i]) * np.linalg.norm(vr[:, i]) / abs(vl[:, i].conj() @ vr[:, i]))
        res["cond"] = cond; say("condition numbers of the modes 0, 1, 2 (scaled l2):", ", ".join(f"{c:.2e}" for c in cond))
    if "cond" in kw:
        t = time.time(); res["pairs"] = []
        res["center_sha256"] = hashlib.sha256(open([a for a in sys.argv[1:] if not a.startswith("--")][0], "rb").read()).hexdigest()
        for z in above + rest[:int(kw["cond"])]:
            d = eigen_data(F, Ls, s, J, M, complex(z)); res["pairs"].append(d)
            say(f"  lambda = {d['re']:.10f}{d['im']:+.10f}i  condition {d['cond']:.2e} (at the centre's rho {d['cond_rho']:.2e})  residual in the block {d['res_block']:.1e}, on the whole grid {d['res_grid']:.1e}")
        say(f"condition numbers and residuals in {time.time() - t:.0f} s")
    return finish(ok, f"spectrum_J{J}_M{M}", res)


def cmd_quotient(F):
    import scipy.linalg as sl
    J, M = int(kw.get("J", 20)), int(kw.get("M", 11)); cut = float(kw.get("cut", -3)); om, rho = F["om"], F["rho"]
    Lam = lam_nu(F, J, 2 * M + 4); L, jr, mu = hill(Lam, om, J, M); Ls, s = scaling(L, J, M, rho); n = len(Ls)
    T, Q, sd = sl.schur(Ls, output="complex", sort=lambda x: x.real > cut); d = np.diag(T)
    say(f"block J={J} M={M}: group Re > {cut}: {sd} of {n} eigenvalues; rest has max Re {d[sd:].real.max():.4f}")
    T22 = T[sd:, sd:]; sv = []
    for t in np.linspace(0, om, int(kw.get("pts", 5))):
        z = LINE + 1j * t; sv.append(np.linalg.svd(z * np.eye(n - sd) - T22, compute_uv=False)[-1]); say(f"  Im z = {t:.3f}: smallest singular value of z - rest = {sv[-1]:.3e}")
    g = d[:sd]; gs = g[(np.abs(g.imag) <= om * (1 + 1e-9))]; above = gs[gs.real >= LINE]; near = [gs[np.argmin(np.abs(gs - z))] for z in (0, 1, 2)]; err = [abs(z - i) for i, z in enumerate(near)]
    say(f"  the group holds {len(above)} eigenvalues in the strip with Re >= {LINE} (claim {CLAIM}); modes 0, 1, 2 within {max(err):.1e}")
    ok = min(sv) > 1e-4 and d[sd:].real.max() < LINE - 1 and len(above) == CLAIM and max(err) < float(kw.get("tol", 1e-6))
    return finish(ok, f"quotient_J{J}_M{M}", dict(group=sd, n=n, restmax=d[sd:].real.max(), sv=sv, strip_count=len(above), err=max(err)))


# ---- the monodromy in theta, enclosed, and the inertia certificate -----------------------------------------------------------
# The mode with eigenvalue lambda is y(theta + pi) = -y(theta) for y' = (A_0(theta) - lambda)/omega y, so -exp(lambda pi/omega) is an
# eigenvalue of the monodromy M = Phi_0(pi).  lambda and lambda + 2 i omega give the same multiplier: the strip is one copy of each mode.
# Re lambda > line  <=>  |exp(-line pi/omega) nu| > 1.  The count outside the unit circle is 3 (the exact modes) plus the number of the quotient, which a
# weighted norm shows is 0.

def logarithmic_abscissa(Cn, nus, D, om, ngrid=400):
    """sup over theta of the largest eigenvalue of the Hermitian part of A(theta) (with the 1/omega), plus the Lipschitz allowance between the grid points"""
    n = len(D); th = (np.arange(ngrid) + 0.5) * np.pi / ngrid; best = -1e300
    Cf = Cn.reshape(len(nus), -1)
    for t in th:
        A = (np.exp(1j * nus * t) @ Cf).reshape(n, n) / om - np.diag(D) / om; best = max(best, float(np.linalg.eigvalsh((A + A.conj().T) / 2)[-1]))
    lip = float(sum(abs(nu) * np.linalg.norm(Cn[i], 2) for i, nu in enumerate(nus)) / om)         # |d/dtheta A| <= lip, so mu changes by at most lip * dtheta
    return best + lip * (np.pi / ngrid) / 2 * 1.001 + 1e-9, best, lip


def enclose_monodromy(Cn, nus, D, om, N, K, rA=0.0, th0=0.0, ld=False):
    """Taylor steps in float64, then a rigorous bound on |M - M_float|_2: the stored polynomials solve y' = A y up to a residual R that is bounded
    term by term (the Taylor tail, the float64 rounding of the recursion, the float64 phases), and e(pi) = int Phi(pi, s) R(s) ds with
    |Phi(t, s)| <= exp(mu (t - s)), mu the largest eigenvalue of the Hermitian part of A over theta.  Returns (M_float, bound, info)."""
    n = len(D); h = np.pi / N; Cf = Cn.reshape(len(nus), -1); nrmA = np.array([np.linalg.norm(Cn[i], 2) for i in range(len(nus))]) / om
    nrmA = nrmA + rA * n / om; nrmA[len(nus) // 2] += float(np.max(D)) / om                                 # |A_nu|_2, the diagonal in nu = 0
    mu, mu_grid, lip = logarithmic_abscissa(Cn, nus, D, om)
    mm = np.arange(K + 1)[:, None]; fact = np.cumprod(np.concatenate([[1.0], np.arange(1, K + 1)]))[:, None]
    Wc = (1j * nus[None, :]) ** mm / fact; Wa = np.abs(nus[None, :]).astype(float) ** mm / fact
    qq = 4.0; abar = float((nrmA * np.exp(qq * np.abs(nus) * h)).sum())                                         # alphabar(q h) = sum |A_nu| e^(|nu| q h)
    dt = np.clongdouble if ld else complex; u2 = 2.0 ** -63 if ld else 2.0 ** -52                                  # 80-bit extended precision when ld
    Phi = np.eye(n, dtype=dt); gam = lambda q: q * u2 * 1.01 / (1 - q * u2)
    total = 0.0; worst = 0.0; infos = []; comp = np.zeros(3)
    for k in range(N):
        th = th0 + k * h; ph = np.exp(1j * nus * th); dph = (np.abs(nus * th) + 6) * 2.0 ** -53
        a = ((Wc * ph[None, :]) @ Cf).reshape(K + 1, n, n) / om; a[0] -= np.diag(D) / om                       # coefficients of A(th + s)
        da = float(sum(((Wa[m] * dph) * nrmA).sum() * h ** m for m in range(K + 1)) * 1.01) + (len(nus) + 8) * 2.0 ** -52 * float(sum(Wa[m] @ nrmA * h ** m for m in range(K + 1)))      # the stored A differs from the true one by at most da (2-norm, s in [0, h])
        ad = a.astype(dt); terms = [Phi]
        for m in range(K):
            acc = ad[0] @ terms[m]
            for q in range(1, m + 1): acc = acc + ad[q] @ terms[m - q]
            terms.append(acc / (m + 1))
        terms = [x.astype(dt) for x in terms]; tf = [x.astype(complex) for x in terms]
        # rounding of the recursion: |e_p| <= gamma sum_k |a_k| |Phi_(p-k)|
        absa = [np.abs(x) for x in a]; absT = [np.abs(x) for x in tf]; rr = 0.0
        for p in range(K):
            S = sum(absa[q] @ absT[p - q] for q in range(p + 1)); rr += h ** p * float(np.linalg.norm(gam((p + 2) * (n + 2)) * S + 0 * S, 2) / (p + 1) * (p + 1))
        phi = [float(np.linalg.norm(x, 2)) for x in tf]
        alph = nrmA @ Wa.T                                                                                    # alpha_q = sum_nu |A_nu| |nu|^q / q!
        tail = 0.0
        for m in range(K + 1): tail += phi[m] * h ** m * abar / (1 - 1 / qq) * qq ** -(K - m)                            # T_r <= 2 alphabar(2h) 2^-r with r = K - m
        # data: the phases of A are exact only to dph; the stored A differs from the true one by at most da (in 2-norm, for s in [0, h])
        fl_end = sum(np.abs(tf[m]) * h ** m for m in range(K + 1)); jump = float(np.linalg.norm(gam(K + 2) * fl_end, 2))
        R = rr + tail + da * sum(phi[m] * h ** m for m in range(K + 1))                                # residual in the norm of the step, times h below
        Rstep = R                                                                                              # sum over p already includes h^p; R(s) <= Rstep for s <= h
        Phi = np.zeros((n, n), dt)
        for m in range(K, -1, -1): Phi = Phi * dt(h) + terms[m]
        # contribution to e(pi): int_(step) exp(mu (pi - s)) R ds + exp(mu (pi - th_(k+1))) jump
        w = np.exp(mu * max(np.pi - th - h, 0)); total += w * (Rstep * h * np.exp(mu * h) + jump * 1.0)
        worst = max(worst, Rstep); comp = np.maximum(comp, [rr, tail, da]) if k else np.array([rr, tail, da])
    Phi = Phi.astype(complex); total += 2.0 ** -52 * float(np.linalg.norm(np.abs(Phi), 2)) * 4; delta = np.pi - N * h; total += abs(delta) * (float(nrmA.sum())) * np.linalg.norm(Phi, 2) * np.exp(mu * np.pi) + 4e-16 * np.linalg.norm(Phi, 2)
    return Phi, float(total), dict(mu=mu, mu_grid=mu_grid, lip=lip, Rmax=worst, normM=float(np.linalg.norm(Phi, 2)), abar=abar, comp=comp.tolist())


def stein(M):
    """X - M^H X M = I by the Schur form M = U T U^H: with Y = U^H X U, Y - T^H Y T = I, solved column by column"""
    from scipy.linalg import schur
    n = M.shape[0]; T, U = schur(M, output="complex"); Y = np.zeros((n, n), complex); TH = T.conj().T
    # (T^H Y T)_(ij) = sum_(p <= i, q <= j) conj(T_pi) Y_pq T_qj, lower-triangular in both indices: solve (i, j) from (p <= i, q <= j) other than (i, j) itself
    for i in range(n):
        for j in range(n):
            acc = (1.0 if i == j else 0.0)
            # sum over (p, q) <= (i, j) of conj(T_pi) Y_pq T_qj with Y_pq known for (p < i) or (q < j) rows/columns processed earlier
            Tc = T[:i + 1, i].conj(); Tq = T[:j + 1, j]
            blk = Y[:i + 1, :j + 1]; s_ = Tc @ blk @ Tq - np.conj(T[i, i]) * Y[i, j] * T[j, j]
            Y[i, j] = (acc + s_) / (1 - np.conj(T[i, i]) * T[j, j])
    return U @ Y @ U.conj().T


def data_error(F, J, eps):
    """crude Lipschitz bound of the operator A(theta) (scaled, with the 1/omega) for a change of Y of size eps in the norm of A_all.md section 2.  Norms are sums of moduli of the
    scaled coefficients; |I| <= rho/2 on powers >= 1 and |B| <= 1/rho; the scaling s_j = (2 (j+1)/rho)^(1/2) of k is at most smax.  Returns the bound on |dA(theta)|_2."""
    rho, om = F["rho"], F["om"]; nm = {k: float(np.abs(F[k]).sum()) for k in ("Y", "c", "W", "Z", "G")}; smax = np.sqrt(2 * (J + 1) / rho)
    dg = 0.25 * rho * (2 * nm["Y"] * eps + eps ** 2); dc = nm["c"] * np.expm1(dg); dW = dc * nm["Y"] + nm["c"] * eps + dc * eps
    dZ = dW / rho; dG = dc * nm["Z"] + nm["c"] * dZ + dc * dZ
    hk = smax * dc; hh = 0.5 * rho * (dG * nm["Y"] + nm["G"] * eps + dG * eps); kh = smax * (0.5 * rho * (dW * nm["Y"] + nm["W"] * eps + dW * eps) + dc)
    return (hk + hh + kh) / om, dict(norms=nm, dc=dc, dW=dW, dZ=dZ, dG=dG, hk=hk, hh=hh, kh=kh)


def contraction(Mq, delta, rho_p=0.9):
    """a weighted norm |v|_C = |C v|_2 in which Mq' = Mq + dM, |dM|_2 <= delta, is a contraction: C is the Cholesky factor of X, X - Mq^H X Mq / rho_p^2 = I.
    Returns (bound on |C Mq' C^-1|_2 over the ball, |C|, |C^-1|, rounding part, eta).  A value below 1 puts every eigenvalue of Mq' inside the unit circle."""
    n = Mq.shape[0]; X = stein(Mq / rho_p); X = (X + X.conj().T) / 2
    C = np.linalg.cholesky(X).conj().T; Ci = np.linalg.inv(C); F = np.eye(n) - C @ Ci; eta = float(np.linalg.norm(F, 2)) + (n + 4) * 4 * 2.0 ** -53 * float(np.linalg.norm(np.abs(C) @ np.abs(Ci), 2))
    N = C @ Mq @ Ci; g = (n + 4) * 4 * 2.0 ** -53 * 1.01
    rnd = float(np.linalg.norm(g * (np.abs(C) @ np.abs(Mq) @ np.abs(Ci)) + 8 * 2.0 ** -53 * np.abs(N), 2))
    nC, nCi = float(np.linalg.norm(C, 2)), float(np.linalg.norm(Ci, 2)); val = (float(np.linalg.norm(N, 2)) + rnd + nC * nCi * delta) / (1 - eta)
    return val, nC, nCi, rnd, eta


def quotient_certificate(F, M, eM, R, sc, J, eps_data, mu, rtail):
    """M: float monodromy, eM: bound on |M - M_model|_2 (numerics), R: the modes (n x 3), sc moves the line to the unit circle.  W: orthonormal basis of the complement of R.
    The quotient by the true modes is Mq' = W^H Pi M' W with Pi the projector along R_true; |Mq' - W^H M W| <= sc (eM + eData) + oblique term."""
    n = M.shape[0]; R = R / np.linalg.norm(R, axis=0)
    Q, _ = np.linalg.qr(R, mode="complete"); W = Q[:, 3:]; W = W - R @ np.linalg.lstsq(R, W, rcond=None)[0]; W, _ = np.linalg.qr(W)
    Ms = M * sc; Mq = W.conj().T @ Ms @ W; g = (n + 4) * 4 * 2.0 ** -53 * 1.01
    rQ = float(np.linalg.norm(g * (np.abs(W).T @ np.abs(Ms) @ np.abs(W)), 2)); dA, dd = data_error(F, J, eps_data)
    eData = np.pi * np.exp(mu * np.pi) * dA                                                                # int |Phi(pi, s)| |dA| |Phi(s, 0)| ds <= pi e^(mu pi) |dA|
    B = float(np.linalg.norm(R.conj().T @ Ms @ W, 2)); kR = 1 / float(np.linalg.svd(R, compute_uv=False)[-1]); rhoR = rtail + float(kw.get("rhoR", 1e-13))
    delta = sc * (eM + eData) * (1 + 1e-9) + rQ + rhoR * kR * B
    val, nC, nCi, rnd, eta = contraction(Mq, delta, float(kw.get("rho_p", 0.9)))
    L = np.linalg.solve(R.conj().T @ R, R.conj().T) @ Ms @ R; lam3 = np.linalg.eigvals(L)
    return dict(delta=float(delta), eData=float(eData), dA=float(dA), B=B, kR=kR, rQ=rQ, contraction=float(val), nC=nC, nCi=nCi, kappaC=nC * nCi, rnd=rnd, eta=eta, rhoR=rhoR,
                rho_q=float(max(abs(np.linalg.eigvals(Mq)))), rtail=rtail, lam3=lam3, tol_delta=float((1 - val) / (nC * nCi)) if val < 1 else 0.0)


def sel_vectors(F, J, s):
    """the closed-form modes 0, 1, 2 at theta = 0 (the sum over mu), in the scaled coordinates (h, k / s), for the block j <= J; also the share of each beyond j = J (up to JF)"""
    cf = closed_forms(F); n = J + 1; cols = []; tail = []; rho = F["rho"]
    for i in range(3):
        h, k = cf[i]; hv = h[:n].sum(1); kv = k[:n].sum(1) / s[n:]; cols.append(np.concatenate([hv, kv]))
        hf = h.sum(1); kf = k.sum(1) / np.sqrt(2 * (np.arange(JF + 1) + 1) / rho); tail.append(np.sqrt((np.abs(hf[n:]) ** 2).sum() + (np.abs(kf[n:]) ** 2).sum()) / np.sqrt((np.abs(hf) ** 2).sum() + (np.abs(kf) ** 2).sum()))
    return np.array(cols).T, max(tail)


def cmd_floquet(F):
    J = int(kw.get("J", 30)); NUc = int(kw.get("NU", 90)); N = int(kw.get("N", 80)); K = int(kw.get("K", 40)); rA = float(kw.get("rA", 1e-12)); om, rho = F["om"], F["rho"]
    t = time.time(); Lam = lam_nu(F, J, NUc + 8); n = J + 1; nus = np.arange(-NUc, NUc + 1); alpha = 0.5
    band = max(float(np.abs(Lam[..., 8 + 2 * NUc + 1:]).max()), float(np.abs(Lam[..., :8]).max())); Lam = Lam[..., 8:-8]        # the entries just beyond the cut
    cutA = 2 * band * (2 * n) / om / (1 - 0.06)                                                                           # the omitted harmonics: geometric tail of the band, spectral norm <= 2n x entry
    s = np.concatenate([np.ones(n), (2 * (np.arange(n) + 1) / rho) ** alpha]); Cn = np.zeros((len(nus), 2 * n, 2 * n), complex)
    for r in range(2):
        for c in range(2): Cn[:, r * n:(r + 1) * n, c * n:(c + 1) * n] = np.moveaxis(Lam[r, c], -1, 0)
    Cn = (Cn * s[None, None, :]) / s[None, :, None]; D = np.concatenate([2 * np.arange(n) + 1, 2 * np.arange(n) + 2]).astype(float)
    say(f"floquet: J={J} n={2 * n} harmonics |nu| <= {NUc}, {N} steps of order {K}; theta-form built in {time.time() - t:.0f} s"); t = time.time()
    ld = kw.get("ld", "1") == "1"
    if ld and np.finfo(np.longdouble).eps > 1e-18: print("this needs the 80-bit np.longdouble of x86 (the machine has 64 bits): use --ld=0 or run on x86-64"); return 2
    M, eM, info = enclose_monodromy(Cn, nus, D, om, N, K, rA, ld=ld)
    say(f"monodromy in {time.time() - t:.0f} s: |M|_2 = {info['normM']:.4g}; |M - M_float|_2 <= {eM:.3e} (residual per unit theta {info['Rmax']:.1e} = rounding {info['comp'][0]:.1e} + Taylor tail {info['comp'][1]:.1e} + phases {info['comp'][2]:.1e}; log-norm bound mu = {info['mu']:.3f})")
    nu = np.linalg.eigvals(M); nu = nu[np.argsort(-np.abs(nu))]; lam = (om / np.pi) * np.log(-nu.astype(complex)); say("multipliers and the modes they belong to (|Im| <= omega):")
    for v, l in zip(nu[:6], lam[:6]): say(f"  nu = {v.real:+.8f}{v.imag:+.8f}i   |nu| = {abs(v):.6f}   lambda = {l.real:.8f}{l.imag:+.8f}i")
    eM += np.pi * np.exp(info['mu'] * np.pi) * cutA; say(f"  harmonics beyond |nu| = {NUc}: entries below {band:.1e}, allowance {np.pi * np.exp(info['mu'] * np.pi) * cutA:.1e} added to the bound")
    sc = np.exp(-LINE * np.pi / om); R, rtail = sel_vectors(F, J, s); q = quotient_certificate(F, M, eM, R, sc, J, float(kw.get("eps", 2.15e-15)), info["mu"], rtail)
    lam3 = (om / np.pi) * np.log(-(q["lam3"] / sc).astype(complex)); err = [abs(z - i) for z, i in zip(sorted(lam3, key=lambda z: -z.real), (2, 1, 0))]; tol = float(kw.get("tol", 1e-6))
    say(f"the three exact modes removed (quotient of dimension {2 * n - 3}, line moved to |nu| = 1): spectral radius {q['rho_q']:.4f}; the modes give lambda = " + ", ".join(f"{z.real:.8f}" for z in sorted(lam3, key=lambda z: -z.real)) + f" (errors {max(err):.1e})")
    say(f"  weighted norm |C v|: |C| |C^-1| = {q['kappaC']:.3g}; |C Mq C^-1| = {q['contraction']:.4f}; it stays below 1 for a change of Mq up to {q['tol_delta']:.2e}")
    say(f"  the change that has to be covered: delta = {q['delta']:.2e} = scale x (numerics {eM:.1e} + data {q['eData']:.1e}, from |dA| {q['dA']:.1e}) + rounding {q['rQ']:.1e} + oblique {q['rhoR'] * q['kR'] * q['B']:.1e} (rho_R {q['rhoR']:.1e} = closed forms beyond j = J {q['rtail']:.1e} + data 1e-13, |R^H M W| {q['B']:.3g})")
    cnt = int((np.abs(q["lam3"]) > 1).sum()); ok_q = q["contraction"] < 1 and cnt == CLAIM; say(f"  eigenvalues of the three modes outside the circle: {cnt}; the quotient has none (contraction {'holds' if q['contraction'] < 1 else 'FAILS'})")
    ok = ok_q and max(err) < tol and (not mutate or True)
    return finish(ok, f"floquet_J{J}", dict(J=J, N=N, K=K, nu=[complex(v) for v in nu[:6]], lam=[complex(v) for v in lam[:6]], eM=eM, line=LINE, **{k: (complex(v) if np.iscomplexobj(v) else v) for k, v in q.items() if k != "lam3"}))


def cmd_blocks(F):
    """the monodromy of the system cut at power J (default 80, float64) split at J0: the blocks that couple the head j <= J0 to the tail j > J0"""
    J = int(kw.get("J", 80)); NUc = int(kw.get("NU", 70)); N = int(kw.get("N", 60)); K = int(kw.get("K", 40)); om, rho = F["om"], F["rho"]; n = J + 1; nus = np.arange(-NUc, NUc + 1)
    Lam = lam_nu(F, J, NUc); s = np.concatenate([np.ones(n), (2 * (np.arange(n) + 1) / rho) ** 0.5]); Cn = np.zeros((len(nus), 2 * n, 2 * n), complex)
    for r in range(2):
        for c in range(2): Cn[:, r * n:(r + 1) * n, c * n:(c + 1) * n] = np.moveaxis(Lam[r, c], -1, 0)
    Cn = (Cn * s[None, None, :]) / s[None, :, None]; D = np.concatenate([2 * np.arange(n) + 1, 2 * np.arange(n) + 2]).astype(float)
    M, eM, info = enclose_monodromy(Cn, nus, D, om, N, K, 0.0, ld=False); res = {}
    say(f"blocks of the monodromy at J = {J} (float64, |M - M_float| <= {eM:.1e} by the same bound, so values below that are not resolved): split at J0")
    for J0 in (24, 32, 40, 48, 56, 64):
        h = np.concatenate([np.arange(J0 + 1), n + np.arange(J0 + 1)]); t = np.setdiff1d(np.arange(2 * n), h)
        b = [float(np.linalg.norm(M[np.ix_(a, c)], 2)) for a, c in ((h, h), (h, t), (t, h), (t, t))]; res[J0] = b
        say(f"  J0 = {J0}: |M_hh| = {b[0]:.4g}, |M_ht| (head from tail) = {b[1]:.2e}, |M_th| (tail from head) = {b[2]:.2e}, |M_tt| = {b[3]:.2e}")
    return finish(True, f"blocks_J{J}", dict(J=J, eM=eM, blocks=res))


def cmd_tail(F):
    """the numerical abscissa (largest eigenvalue of the Hermitian part) of the scaled operator A(theta) = -D + C(theta), restricted to the powers j >= J0, over theta in [0, pi):
    below zero means the part beyond J0 loses norm in l2 by itself, whatever it is fed (the margin of the far part)"""
    J = int(kw.get("J", 80)); NUc = int(kw.get("NU", 70)); om, rho = F["om"], F["rho"]; n = J + 1; nus = np.arange(-NUc, NUc + 1); alpha = float(kw.get("alpha", 0.5))
    Lam = lam_nu(F, J, NUc); s = np.concatenate([np.ones(n), (2 * (np.arange(n) + 1) / rho) ** alpha]); th = np.pi * (np.arange(int(kw.get("pts", 48))) + 0.5) / int(kw.get("pts", 48)); res = {}
    Cn = np.zeros((len(nus), 2 * n, 2 * n), complex)
    for r in range(2):
        for c in range(2): Cn[:, r * n:(r + 1) * n, c * n:(c + 1) * n] = np.moveaxis(Lam[r, c], -1, 0)
    Cn = (Cn * s[None, None, :]) / s[None, :, None]; D = np.concatenate([2 * np.arange(n) + 1, 2 * np.arange(n) + 2]).astype(float)
    As = [(np.tensordot(np.exp(1j * nus * t), Cn, axes=(0, 0)) - np.diag(D)) for t in th]
    say(f"numerical abscissa of the scaled A(theta) (alpha = {alpha}, without the 1/omega) on the powers j >= J0, J = {J}, {len(th)} values of theta")
    for J0 in (0, 10, 20, 30, 40, 60):
        idx = np.concatenate([np.arange(J0, n), n + np.arange(J0, n)]); top = max(float(np.linalg.eigvalsh((B[np.ix_(idx, idx)] + B[np.ix_(idx, idx)].conj().T) / 2)[-1]) for B in As); res[J0] = top
        say(f"  J0 = {J0}: {top:+.2f}")
    return finish(res[20] < -0.1 - 1 and res[0] > 0, f"tail_J{J}", dict(abscissa=res))


def cmd_resolvent(F):
    """the smallest singular value of z - L (the whole block, scaled) at z = line + i t, for the scalings alpha = 0, 1/2, 1: the size of the resolvent that the three modes
    (and the next ones) make on the line; a Gershgorin or numerical-range bound has to beat it"""
    J, M = int(kw.get("J", 20)), int(kw.get("M", 11)); om, rho = F["om"], F["rho"]; Lam = lam_nu(F, J, 2 * M + 4); L, jr, mu = hill(Lam, om, J, M); res = {}
    for alpha in (0.0, 0.5, 1.0):
        Ls, s = scaling(L, J, M, rho, alpha); n = len(Ls); sv = []
        for t in (0.0, om / 2, om): sv.append(float(np.linalg.svd((LINE + 1j * t) * np.eye(n) - Ls, compute_uv=False)[-1]))
        H = (Ls + Ls.conj().T) / 2; top = float(np.linalg.eigvalsh(H)[-1]); res[alpha] = (sv, top)
        say(f"alpha = {alpha}: smallest singular value of z - L at Im z = 0, omega/2, omega: " + ", ".join(f"{v:.2e}" for v in sv) + f"; top eigenvalue of the Hermitian part of L: {top:+.3g}")
    return finish(min(min(v[0]) for v in res.values()) < 1e-5, f"resolvent_J{J}_M{M}", dict(res={str(k): v for k, v in res.items()}))


def float_block(path, J, M, tj):
    """the scaled block of spectrum, in float64 (mode_dd.py --compare), the fields by direct convolution"""
    kw["direct"] = "1"; F = fld(path); L = hill(lam_nu(F, J, 2 * M + 4), F["om"], J, M)[0]; Ls = scaling(L, J, M, F["rho"])[0]
    d = tj ** np.tile(np.repeat(np.arange(J + 1), M + 1), 2); Ls *= d[None, :]; Ls /= d[:, None]; return Ls


def main():
    arg = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(arg) < 2 or arg[1] not in ("check", "spectrum", "quotient", "floquet", "blocks", "tail", "resolvent"): print(__doc__); return 2
    if kw.get("prec", "f64") not in ("f64", "dd") or (kw.get("prec") == "dd" and arg[1] != "spectrum"): print("--prec=dd goes with spectrum only"); return 2
    if kw.get("prec") == "dd":
        import mode_dd                                       # needs multidouble (requirements-dd.txt)
        return mode_dd.spectrum(arg[0], kw, finish, float_block)
    F = fld(arg[0]); return dict(check=cmd_check, spectrum=cmd_spectrum, quotient=cmd_quotient, floquet=cmd_floquet, blocks=cmd_blocks, tail=cmd_tail, resolvent=cmd_resolvent)[arg[1]](F)


if __name__ == "__main__": sys.exit(main())
