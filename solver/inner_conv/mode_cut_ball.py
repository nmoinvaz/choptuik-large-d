#!/usr/bin/env python3
"""mode_cut_ball.py: criterion (**) of proof/A_all_modes_cut.md in ball arithmetic (python-flint arb/acb) for one centre and one head (J, N) (#361, P13; proof/A_all_modes_cut.md section 9).

    mode_cut_ball.sh CENTRE.json RAWDIR J N [PROCS]       the whole run for solution 2 (profile, steps, chain, Schur form, cells, assembly); appends a row to data/mode_cut_ball.csv; exit 0 when (**) holds and the count is 5
    mode_cut_ball.py profile CENTRE --Js=80 --JM=128 --NUc=90 --nth=1280 --af=0.2 --q=0.8 --abs=1.37e-20 --tailmult=2e4 --kappa=1e-4 --sigmas=... --Ns=101 --procs=4 --out=CACHE.npz [--ref=FLOAT_CACHE.npz]
    mode_cut_ball.py run CENTRE --J=80 --N=101 --K=256 --m=40 --prec=128 --sprec=96 --procs=4 --want=5 --cache=CACHE.npz --dir=STEPS --csv=data/mode_cut_ball.csv --label=...   resumable: steps, M.txt, rows.npz, eta.npz, cb_*.npz in --dir
    mode_cut_ball.py prop CENTRE --J=40 --N=101 --K=256 --m=36 --prec=128 --out=DIR [--only=k,..] [--csv=data/mode_cut_ball_radius.csv]     enclosed Taylor steps and the monodromy's radius (--only: timing)
    mode_cut_ball.py rem CENTRE --J=80 --N=101                        the remainder bound of Lemma T over K and m
    mode_cut_ball.py resolv CENTRE --J=80 --N=101 [--csv=data/mode_cut_ball_resolvent.csv]   Lemma 4 at size on the float64 monodromy of mode_cut.py, against mode_cut.Resolvent
    mode_cut_ball.py planted [--L=24 --J=12 --beta=3.0 --K=64 --m=24 --expect=close|refuse --csv=data/mode_cut_ball.csv --label=...]    a planted system proved end to end against float64 DOP853
    mode_cut_ball.py compare --float=data/mode_cut_ball_float64.csv --ball=data/mode_cut_ball.csv --label=sol2_J40_N101_K256_nth256     float64 numbers against these bounds; the float64 file is written by
        mode_cut.py logprofile CENTRE --Js=40 --JM=128 --NUc=90 --nth=256 --af=0.2 --q=0.8 --abs=1.37e-20 --tailmult=2e4 --kappa=1e-4 --sigmas=0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.6 --Ns=101 --out=CACHE.npz, then
        mode_cut.py run CENTRE CACHE.npz --Js=40 --Ns=101 --K=256 --Nmax=101 --label=J40 --out=data/mode_cut_ball_float64.csv
    mode_cut_ball.py check CENTRE --J=8 --N=20 | taylor CENTRE | rescheck CENTRE --dir=STEPS --K=64 | plant CENTRE --dir=STEPS --K=64 | controls CENTRE      checks; `controls` runs each with its mutation (exit 1)

Every bound is made in python-flint balls and rounded outward.  Trusted: python-flint 0.9.0 / FLINT 3.6.0 (arb, acb, acb_mat), the JSON parser (the data), numpy/scipy only to *guess* (a float64 Schur form, a Sylvester solution,
eigenvectors) that is then verified in balls, the float64 majorants of mode_tail.py (sequences, tails, allowances: nonnegative sums, factor 1 + 1e-12 each), float64 sums of the upper bounds made here (factor 1 + 1e-9).
Needs no 80-bit np.longdouble.  --mutate=NAME makes the check of its command exit 1.  Output goes to the paths given (the raw-data repository's task folder for a real run); data/mode_cut_ball.csv, data/mode_cut_ball_radius.csv, data/mode_cut_ball_profile.csv and
data/mode_cut_ball_resolvent.csv are written by `run` / `planted`, `prop`, `profile`, `resolv` with --csv (mode_cut_ball.sh passes the first and the third)."""
import csv
import json
import math
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")      # the guesses are small; BLAS threads would oversubscribe the forked workers
import numpy as np
from flint import acb, acb_mat, acb_poly, arb, arb_mat, ctx, fmpq, fmpz

HERE = os.path.dirname(os.path.abspath(__file__))
KW = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = KW.get("mutate", "")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
PREC = int(KW.get("prec", 128))
SPREC = int(KW.get("sprec", PREC))      # precision of the Taylor steps (the monodromy radius is about 2e7 times the larger of the remainder bound and 2^-SPREC)


def say(*a): print(*a, flush=True)


def peak_gb():
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e6


def up(x):
    """a float64 upper bound of the arb/mag x (rounded outward)"""
    return float(arb(x).upper()) if not isinstance(x, float) else x


def ub(x):
    """float upper bound of |x| for an arb"""
    return float(abs(x).upper())


# ---- the centre's fields in balls --------------------------------------------------------------------------------------------------------

class Fields:
    """c, W, Z, G of the centre by mode_second.fields in balls: Y exact (hi + lo of the stored double-double), every field a list over the power j of acb_poly in the harmonic mu (coefficient index mu + MF).
    Only powers j <= JF are kept, as in the float64 code (the fields' entries below JF - 1 do not depend on JF)"""
    def __init__(s, path, JF, MF=215):
        d = json.load(open(path)); s.JF, s.MF = JF, MF; L = 2 * MF + 1; s.L = L; fr = d["rho"]; s.rho = arb(fmpq(*[int(x) for x in fr.split("/")])) if "/" in fr else arb(fr)
        s.om = arb(d["omega"]); s.om_str = d["omega"]; rows = {}
        for r in d["Y"]:
            if r[0] <= JF: rows.setdefault(r[0], {})[r[1] + MF] = acb(r[2], r[3]) + acb(r[4], r[5])
        zero = acb(0)
        s.Y = [acb_poly([rows.get(j, {}).get(i, zero) for i in range(L)]) for j in range(JF + 1)]; rho, om = s.rho, s.om
        E = [x * arb(0.5) for x in s.mul(s.Y, s.Y)]; c = [acb_poly([1]).left_shift(MF)] + [None] * JF
        for j in range(1, JF + 1):
            acc = acb_poly()
            for m in range(1, j + 1): acc = acc + E[m - 1] * c[j - m]
            c[j] = (acc.right_shift(MF).truncate(L)) * (rho / (2 * j))
        s.c = c; s.W = s.mul(c, s.Y); Z = []
        for j in range(JF):
            cf = s.W[j + 1].coeffs(); cf = cf + [acb(0)] * (L - len(cf))
            Z.append(acb_poly([cf[i] * ((2 * (j + 1)) / rho) / (acb(2 * j + 2) + acb(0, 1) * (i - MF) * om) for i in range(L)]))
        Z.append(acb_poly()); s.Z = Z; s.G = s.mul(c, Z)

    def mul(s, a, b):
        out = []
        for j in range(s.JF + 1):
            acc = acb_poly()
            for i in range(j + 1):
                if a[i].length() and b[j - i].length(): acc = acc + a[i] * b[j - i]
            out.append(acc.right_shift(s.MF).truncate(s.L))
        return out


def lam_nu(F, J, NU):
    """Lam[(r, c, j, jp)] = acb_poly in nu (coefficient index nu + NU, |nu| <= NU) of the entry (type r, power j) <- (type c, power jp), without the diagonal, as mode_second.lam_nu"""
    MF, rho = F.MF, F.rho; win = 2 * NU + 1; Lam = {}
    def prod(f, g, a, b): return (f[a] * g[b]).right_shift(2 * MF - NU).truncate(win)
    cw = lambda k: F.c[k].right_shift(MF - NU).truncate(win)
    GY = [[prod(F.G, F.Y, a, b) if a + b <= J else None for b in range(J + 1)] for a in range(J + 1)]
    WY = [[prod(F.W, F.Y, a, b) if a + b <= J else None for b in range(J + 1)] for a in range(J + 1)]
    cws = [cw(k) for k in range(J + 2)]
    for j in range(J + 1):
        for jp in range(j + 1): Lam[(0, 1, j, jp)] = cws[j - jp]
        for jp in range(j):
            d = j - 1 - jp; acc = acb_poly()
            for a in range(d + 1): acc = acc + GY[a][d - a] * (rho / (2 * (j - a)))
            Lam[(0, 0, j, jp)] = acc
        for jp in range(j + 2):
            if jp > J: continue
            acc = cws[j + 1 - jp] * ((2 * (j + 1)) / rho)
            for a in range(j + 1):
                b = j - jp - a
                if b >= 0: acc = acc + WY[a][b] * (arb(j + 1) / (j + 1 - a))
            Lam[(1, 0, j, jp)] = acc
    return Lam


class Head:
    """the scaled head y' = A y on layers 0..J (rows h_0..h_J, k_0..k_J, k scaled by 1/s_j, s_j = sqrt(2(j+1)/rho)), harmonics |nu| <= N, A = (sum_nu C_nu e^(i nu theta) - D)/omega.
    The nonzero entries are kept as rows of an acb_mat `St` (entry, harmonic) over the harmonics that are not identically zero (`nus`)"""
    def __init__(s, F, J, N, Lam=None):
        s.F, s.J, s.N = F, J, N; n = J + 1; s.n = 2 * n; Lam = Lam or lam_nu(F, J, N); rho = F.rho
        sc = [arb(1)] * n + [(arb(2 * (j + 1)) / rho).sqrt() for j in range(n)]; s.scale = sc
        s.D = [2 * j + 1 for j in range(n)] + [2 * j + 2 for j in range(n)]; ent = []; polys = []
        for (r, c, j, jp), p in Lam.items():
            if j <= J and jp <= J and p.length():
                cf = p.coeffs(); cf = cf + [acb(0)] * (2 * N + 1 - len(cf)); f = sc[c * n + jp] / sc[r * n + j]
                ent.append((r * n + j, c * n + jp)); polys.append([x * f for x in cf])
        nzcol = [i for i in range(2 * N + 1) if any(not (p[i] == 0) for p in polys)]; s.nus = [i - N for i in nzcol]; s.ent = ent
        s.St = acb_mat(len(ent), len(nzcol), [p[i] for p in polys for i in nzcol])

    @classmethod
    def from_arrays(cls, C, D, om, nus, J, L):
        """a head from float arrays (planted systems): C[len(nus), 2L, 2L] complex harmonic matrices (the layers 0..L-1, rows h then k), D diagonal, om float; the head keeps the layers <= J.  Floats are taken as exact"""
        s = cls.__new__(cls); n = J + 1; s.J, s.N = J, (len(nus) - 1) // 2; s.n = 2 * n; s.F = type("F", (), {})(); s.F.om = arb(om); s.F.rho = None; ix = np.concatenate([np.arange(n), L + np.arange(n)]); s.D = [float(x) for x in D[ix]]; s.scale = [arb(1)] * (2 * n)
        Ch = C[:, ix][:, :, ix]; nz = np.abs(Ch).sum(0) > 0; ent = [(i, j) for i in range(2 * n) for j in range(2 * n) if nz[i, j]]; cols = [q for q in range(len(nus)) if np.abs(Ch[q]).max() > 0]; s.nus = [int(nus[q]) for q in cols]; s.ent = ent
        s.St = acb_mat(len(ent), len(cols), [acb(float(Ch[q][i, j].real), float(Ch[q][i, j].imag)) for (i, j) in ent for q in cols]); return s

    def coef(s, th0, h, m):
        """W[nu, l] = h e^(i nu th0) (i nu h)^l / l!  / omega  for l = 0..m (rows over the nonzero harmonics): h A(th0 + h x) = sum_l (St W)_l x^l, the diagonal of A_0 excluded"""
        om = s.F.om; I = acb(0, 1); out = []
        for nu in s.nus:
            ph = (I * nu * th0).exp(); t = ph * h / om; row = []
            for l in range(m + 1): row.append(t); t = t * (I * nu * h) / (l + 1)
            out.append(row)
        return acb_mat(len(s.nus), m + 1, [x for r in out for x in r])

    def A_l(s, th0, h, m):
        """the Taylor coefficients (in x, theta = th0 + h x, theta0, h arb) of A as a list of m + 1 acb_mat (n x n)"""
        P = s.St * s.coef(th0, h, m); n = s.n; om = s.F.om; res = []
        for l in range(m + 1):
            ents = [acb(0)] * (n * n)
            for e, (i, k) in enumerate(s.ent): ents[i * n + k] = P[e, l]
            if l == 0:
                for i in range(n): ents[i * n + i] = ents[i * n + i] - arb(s.D[i]) / om * h
            res.append(acb_mat(n, n, ents))
        return res


# ---- balls to floats, files ----------------------------------------------------------------------------------------------------------------

SAFE = 1 + 1e-9          # sums of at most 1e7 nonnegative float64 upper bounds: relative rounding error below 1.2e-9 (Higham, gamma_n); every float sum of bounds below carries it


def fup(x):
    """float64 >= the arb x (its upper end, rounded to nearest then widened by 2.3e-16 relative)"""
    f = float(x.upper()); return f * (1 + 2.3e-16) if f >= 0 else f * (1 - 2.3e-16)


def flo(x):
    """float64 <= the arb x"""
    f = float(x.lower()); return f * (1 - 2.3e-16) if f >= 0 else f * (1 + 2.3e-16)


def abs_up(M):
    """float64 array (n x m) of upper bounds of |entry| of an acb_mat"""
    return np.array([fup(abs(x)) for x in M.entries()]).reshape(M.nrows(), M.ncols())


def fro_up(M): return math.sqrt(float((abs_up(M) ** 2).sum())) * SAFE


def mid_np(M):
    """complex128 array of the midpoints (nearest float; for guesses only)"""
    return np.array([complex(float(x.real.mid()), float(x.imag.mid())) for x in M.entries()]).reshape(M.nrows(), M.ncols())


def dump_mat(M, path):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        f.write(f"{M.nrows()} {M.ncols()} {ctx.prec}\n")
        for x in M.entries():
            t = []
            for y in (x.real, x.imag):
                m, e = y.mid().man_exp(); t += [str(m), str(e), repr(fup(y.rad()) if y.rad() != 0 else 0.0)]
            f.write(" ".join(t) + "\n")
    os.replace(tmp, path)


def load_mat(path):
    with open(path) as f:
        r, c, pr = [int(x) for x in f.readline().split()]; old = ctx.prec; ctx.prec = max(old, pr) + 64; ents = []
        for line in f:
            t = line.split(); parts = []
            for i in (0, 3):
                y = arb((fmpz(t[i]), fmpz(t[i + 1])))
                if float(t[i + 2]) != 0: y = y + arb(0, float(t[i + 2]))
                parts.append(y)
            ents.append(acb(parts[0], parts[1]))
        ctx.prec = old
    return acb_mat(r, c, ents)


# ---- the enclosed Taylor step ----------------------------------------------------------------------------------------------------------------

def harmonic_norms(H):
    A = abs_up(H.St) ** 2; return [math.sqrt(float(A[:, q].sum())) * SAFE for q in range(A.shape[1])]


def remainder_lemma(H, h, m, nrm=None):
    """Lemma T (Taylor remainder of one step).  A(th0 + t) = sum_l a_l t^l with ||a_l|| <= alpha_l = sum_nu ||C_nu|| |nu|^l / (l! w) + [l = 0] max D / w (entire in t).  The Taylor coefficients Phi_p of the solution
    of Phi' = A Phi, Phi(0) = 1 obey (p + 1) Phi_(p+1) = sum_(l <= p) a_l Phi_(p-l), so ||Phi_p|| <= q_p, the coefficients of q = exp(int_0^t alpha) >= 0 (induction).  All q_p >= 0, so q_p rho^p <= q(rho) for every rho > 0, and
    q(rho) <= Q(rho) = exp((rho (||C_0|| + max D) + sum_(nu != 0) ||C_nu|| (e^(|nu| rho) - 1)/|nu|) / w).  So for 0 <= t <= h < rho
    ||Phi(t) - sum_(p <= m) Phi_p t^p||_2 <= sum_(p > m) q_p h^p <= Q(rho) (h/rho)^(m+1) / (1 - h/rho).  Returns the least bound (arb upper, float) over rho = c h, c = 1.5 .. 64 and the c"""
    nrm = nrm or harmonic_norms(H); om = H.F.om; best = None
    for cc in (1.5, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64):
        rho = arb(h * cc); ex = arb(0)
        for q, nu in enumerate(H.nus):
            ex = ex + (arb(nrm[q]) * (rho if nu == 0 else ((abs(nu) * rho).exp() - 1) / abs(nu)))
        ex = (ex + rho * max(H.D)) / om; Q = ex.exp(); rem = Q * (arb(1) / cc) ** (m + 1) / (1 - arb(1) / cc); f = fup(rem)
        if best is None or f < best[0]: best = (f, cc)
    return best


def taylor_step(H, k, K, m, rem=None, nrm=None):
    """the ball matrix of Phi(th_(k+1), th_k), th_k = k pi / K: Taylor polynomial of order m (balls) plus the remainder ball of Lemma T (every entry gets +- eps, |R_ij| <= ||R||_2).  --mutate=norem sets the
    remainder to 0 (the order-vs-longer-order comparison of `controls` must catch it)"""
    h = arb.pi() / K; th0 = arb.pi() * k / K; n = H.n; A = H.A_l(th0, h, m); eps = rem if rem is not None else remainder_lemma(H, float(h) * (1 + 1e-15), m, nrm)[0]
    if MUT == "norem": eps = 0.0
    Pm = [acb_mat(n, n, [acb(1) if i // n == i % n else acb(0) for i in range(n * n)])]
    for p in range(m):
        S = A[0] * Pm[p]
        for l in range(1, p + 1): S = S + A[l] * Pm[p - l]
        Pm.append(S * (arb(1) / (p + 1)))
    T = Pm[0]
    for p in range(1, m + 1): T = T + Pm[p]
    if eps > 0:
        b = acb(arb(0, eps), arb(0, eps)); T = T + acb_mat(n, n, [b] * (n * n))
    return T


def step_path(d, k): return os.path.join(d, f"step_{k:04d}.txt")


_H = None


def _step_worker(a):
    ks, d, K, m, rem, nrm = a; ctx.threads = 1; out = []; ctx.prec = SPREC
    for k in ks:
        if os.path.exists(step_path(d, k)): continue
        t0 = time.time(); dump_mat(taylor_step(_H, k, K, m, rem, nrm), step_path(d, k)); out.append((k, time.time() - t0))
    return out


def build_head(path, J, N, JF=None):
    t0 = time.time(); F = Fields(path, JF or J + 3); H = Head(F, J, N); say(f"head J={J} N={N}: n {H.n}, {len(H.ent)} entries, {len(H.nus)} harmonics, fields and matrices {time.time() - t0:.0f} s"); return H


def make_steps(H, K, m, d, procs):
    """the K Taylor steps, one file each (resumable), the steps split over forked processes (python-flint objects are shared copy-on-write)"""
    global _H; _H = H; os.makedirs(d, exist_ok=True); h = float(arb.pi() / K) * (1 + 1e-15); nrm = harmonic_norms(H); rem, cc = remainder_lemma(H, h, m, nrm); say(f"Lemma T: remainder bound {rem:.2e} per step (m = {m}, rho = {cc} h)")
    only = [int(x) for x in KW["only"].split(",")] if "only" in KW else list(range(K)); jobs = [(only[i::procs], d, K, m, rem, nrm) for i in range(procs)]; t0 = time.time()
    if procs == 1: res = [_step_worker(jobs[0])]
    else:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(procs) as pool: res = pool.map(_step_worker, jobs)
    ts = [t for r in res for _, t in r]; say(f"steps: {len(ts)} new, {np.mean(ts) if ts else 0:.1f} s each ({time.time() - t0:.0f} s wall)"); return rem


def cmd_prop(path):
    J, N, K, m = int(KW.get("J", 20)), int(KW.get("N", 40)), int(KW.get("K", 64)), int(KW.get("m", 30)); d = KW["out"]; procs = int(KW.get("procs", 1)); t0 = time.time(); ctx.prec = PREC
    H = build_head(path, J, N); rem = make_steps(H, K, m, d, procs); ctx.prec = PREC
    if "only" in KW: say(f"only steps {KW['only']} done (timing run), peak memory {peak_gb()[0]:.2f} GB, children {peak_gb()[1]:.2f} GB"); return 0
    M = load_chain(d, K); mr = max(max(fup(x.real.rad()), fup(x.imag.rad())) for x in M.entries()); A = abs_up(M)
    fr = rad_fro(M); say(f"J={J} N={N} K={K} m={m} prec={SPREC}: monodromy |M|_F {np.linalg.norm(A):.4e}, max entry radius {mr:.2e}, Frobenius radius {fr:.2e}  ({time.time() - t0:.0f} s)")
    if "csv" in KW: csv_row(KW["csv"], dict(J=J, N=N, K=K, m=m, step_bits=SPREC, taylor_rem=rem, max_entry_radius=mr, frobenius_radius=fr, amplification=mr / max(rem, 2.0 ** -SPREC), normM_F=float(np.linalg.norm(A))))
    return 0


# ---- Lemma 4: the verified Schur form and the resolvent on the circle -------------------------------------------------------------------------

def eye(n): return acb_mat(n, n, [acb(1) if i // n == i % n else acb(0) for i in range(n * n)])


def from_np(X): return acb_mat(X.shape[0], X.shape[1], [acb(float(z.real), float(z.imag)) for z in X.ravel()])


def norm2_up(P):
    """upper bound of the spectral norm of an acb_mat: the least of the Frobenius norm and sqrt(|P|_1 |P|_inf)"""
    A = abs_up(P); return min(math.sqrt(float((A * A).sum())), math.sqrt(float(A.sum(0).max() * A.sum(1).max()))) * SAFE


def blocks(B, sd):
    n = B.nrows(); E = B.entries(); g = lambda r0, r1, c0, c1: acb_mat(r1 - r0, c1 - c0, [E[i * n + j] for i in range(r0, r1) for j in range(c0, c1)])
    return g(0, sd, 0, sd), g(0, sd, sd, n), g(sd, n, sd, n)


class BallResolvent:
    """Lemma 4 with every step verified in balls.  M is an exact (midpoint) acb_mat.  A float64 ordered Schur form of M (the eigenvalues with modulus above r first, sd of them) is the guess; Newton steps for the invariant subspace
    (Sylvester solves in float64, residuals in balls) and Newton-Schulz steps for Q (Q (3 - Q^H Q)/2) refine it at working precision.  Then with the exact dyadic matrix Q and Z = Q^H (balls):
      G = Z Q - 1 (ball), delta = |G|_F < 1: Q^-1 = (1 + G)^-1 Z, |Q| <= sqrt(1 + delta), |Q^-1| <= sqrt(1 + delta)/(1 - delta);
      B = Z M Q (ball); T = [[B11, B12], [0, B22]] with the midpoints (exact); then M = Q T Q^-1 + dM, |dM| <= |Q||Q^-1| (|B - T| + delta |T|)/(1 - delta) = epsQ  (B_true = (1 + G)^-1 B, B_true - T = (1 + G)^-1 (B - T - G T)).
    So M^ := Q T Q^-1 is exactly block triangular in the basis Q and the criterion's M~ is M^; epsQ is part of the numerical error.  T11 (sd x sd) by acb_mat.eig (rigorous isolation and eigenvectors, V^-1 by ball inversion),
    T22's Neumann series by sub-multiplicativity (Lemma 4 of the note), X1 the Sylvester solution of T11 X - X T22 = T12 refined to a residual Res (ball), whose term R11 Res R22 is carried"""
    def __init__(s, M, r, iters=6, K0max=400, K2=None, verbose=True):
        s.r = r; s.n = n = M.nrows(); rf = float(r.mid()); t0 = time.time(); Mf = mid_np(M)
        from scipy.linalg import schur, solve_sylvester
        T0, Q0, sd = schur(Mf, output="complex", sort=lambda x: abs(x) > rf); s.sd = sd; Q = from_np(Q0); I = eye(n); It = 0
        for It in range(iters):
            Z = Q.conjugate().transpose(); Q = (Q * (I - (Z * Q - I) * arb(0.5))).mid(); Z = Q.conjugate().transpose(); B = (Z * (M * Q)).mid(); Bf = mid_np(B); res = float(np.abs(Bf[sd:, :sd]).max()) if sd else 0.0
            if verbose: say(f"  schur refinement {It}: |T21| {res:.2e}")
            if res < 1e-28 and It >= 1: break
            Y = solve_sylvester(Bf[sd:, sd:], -Bf[:sd, :sd], -Bf[sd:, :sd]); K = np.zeros((n, n), complex); K[sd:, :sd] = Y; K[:sd, sd:] = -Y.conj().T; Q = (Q + Q * from_np(K)).mid()
        s.Q = Q; s.Z = Z = Q.conjugate().transpose(); G = Z * Q - I; s.delta = delta = fro_up(G)
        if not delta < 1e-12: raise RuntimeError(f"Q is not unitary enough: {delta:.1e}")
        B = Z * (M * Q); T11, T12, T22 = [x.mid() for x in blocks(B, sd)]; s.T11, s.T12, s.T22 = T11, T12, T22; Tm = acb_mat(n, n, [acb(0)] * (n * n)); ent = list(Tm.entries())
        for blk, r0, c0 in ((T11, 0, 0), (T12, 0, sd), (T22, sd, sd)):
            for i in range(blk.nrows()):
                for j in range(blk.ncols()): ent[(r0 + i) * n + c0 + j] = blk[i, j]
        Tm = acb_mat(n, n, ent); eB = fro_up(B - Tm); nT = fro_up(Tm); nQ = math.sqrt(1 + delta); nQi = nQ / (1 - delta); s.nQ, s.nQi = nQ, nQi
        s.epsQ = nQ * nQi * (eB + delta * nT) / (1 - delta) * SAFE; s.eB = eB
        s.Z1 = acb_mat(sd, n, Z.entries()[:sd * n]); s.Z2 = acb_mat(n - sd, n, Z.entries()[sd * n:]); m2 = n - sd
        # T11 = V diag(w) V^-1
        if sd:
            ev, V = T11.eig(right=True); s.w = ev; s.V = V; s.Vi = V.inv(); dist = [abs(w) - r for w in ev]; s.dist = np.array([flo(d) for d in dist])
            if not (s.dist > 0).all(): raise RuntimeError(f"an eigenvalue of T11 is not outside the circle: {s.dist}")
            Va = abs_up(V); s.vn = np.sqrt((Va ** 2).sum(0)) * SAFE; s.delta11 = float(s.dist.min()); s.R11 = fro_up(V) * fro_up(s.Vi) / s.delta11 * SAFE
        else: s.w = []; s.dist = np.zeros(0); s.vn = np.zeros(0); s.delta11 = 1.0; s.R11 = 0.0
        # the interior block's Neumann series
        rl = flo(r); P = eye(m2); acc = 0.0; s.K0 = None; Ps = [P]; rk = 1.0
        for k in range(1, K0max + 1):
            acc += norm2_up(P) / rl ** k * SAFE; P = T22 * P; th = norm2_up(P) / rl ** k * SAFE
            if th < 0.5 and k >= 4: s.K0 = k; s.theta = th; s.R22 = acc / (1 - th) * SAFE; break
        if s.K0 is None: raise RuntimeError("the Neumann series of T22 does not close")
        s.T22P = P                                                                             # T22^K0
        # X1: T11 X - X T22 = T12 refined
        if sd:
            X = from_np(solve_sylvester(mid_np(T11), -mid_np(T22), mid_np(T12)))
            for it in range(5):
                Res = T11 * X - X * T22 - T12; rn = fro_up(Res)
                if rn < 1e-28: break
                X = (X + from_np(solve_sylvester(mid_np(T11), -mid_np(T22), -mid_np(Res)))).mid()
            s.X1 = X; s.resX = rn
        else: s.X1 = acb_mat(0, m2, []); s.resX = 0.0
        K2 = K2 or 2 * s.K0 + 20; Y = s.X1; acc = 0.0
        for k in range(1, K2 + 1):
            if sd: acc += norm2_up(Y) / rl ** k * SAFE; Y = Y * T22
        s.K2 = K2; s.S2 = (acc + (norm2_up(Y) / rl ** K2 * s.R22 if sd else 0.0)) * SAFE
        s.RX = float(sum(s.vn[i] * fro_up(acb_mat(1, m2, (s.Vi * s.X1).entries()[i * m2:(i + 1) * m2])) / s.dist[i] for i in range(sd))) * SAFE if sd else 0.0
        s.Rres = s.R11 * s.resX * s.R22 * SAFE
        s.Rnorm = (s.R11 + s.RX + s.S2 + s.R22 + s.Rres) * nQ * nQi * SAFE
        if verbose: say(f"  Schur: sd {sd}, delta {delta:.1e}, epsQ {s.epsQ:.1e}, K0 {s.K0} theta {s.theta:.3f} |R22| {s.R22:.3e} |R11| {s.R11:.3e} |X R22| {s.S2:.3e} |R| {s.Rnorm:.3e}, Sylvester residual {s.resX:.1e}, eigenvalues outside: {[round(abs(complex(w)), 4) for w in s.w]}  ({time.time() - t0:.0f} s)")

    def apply(s, X, K1=None):
        """per column c of the acb_mat X (n x m), an upper bound of sup over |z| = r of |(z - M^)^-1 X[:, c]|:  |Q| |R(z) Q^-1 x|, with Q^-1 x = xh + e, xh = Z x, |e| <= delta/(1 - delta) |xh|;
        for xh = (x1, x2): |R(z) xh| <= |R11 (x1 + X1 x2)| + |X1 u| + |u| + |R11 Res u| with u = R22 x2 = sum_k z^-(k+1) T22^k x2 (the first K1 terms by moduli, the rest through T22^K0), and
        |R11 y| <= sum_i |v_i| |(V^-1 y)_i| / dist_i for every z on the circle; the error e is carried by the whole matrix bound."""
        r = s.r; rl = flo(r); sd = s.sd; K1 = K1 or 2 * s.K0; m = X.ncols(); colnorm = lambda A: np.sqrt((abs_up(A) ** 2).sum(0)) * SAFE
        if MUT == "noresolvent": return colnorm(X) / rl
        x2 = s.Z2 * X; x1 = s.Z1 * X if sd else None; xh = np.sqrt(colnorm(x2) ** 2 + (colnorm(x1) ** 2 if sd else 0.0)); U = np.zeros(m); V = np.zeros(m); Y = x2
        for j in range(K1):
            U += colnorm(Y) / rl ** (j + 1)
            if sd: V += colnorm(s.X1 * Y) / rl ** (j + 1)
            Y = s.T22 * Y
        ty = colnorm(Y) / rl ** K1; U = (U + ty * s.R22) * SAFE; V = (V + ty * s.S2) * SAFE
        if sd:
            y1 = s.Vi * (x1 + s.X1 * x2); Ay = abs_up(y1); A = ((s.vn[:, None] * Ay) / s.dist[:, None]).sum(0) * SAFE
        else: A = np.zeros(m)
        out = A + V + U + s.R11 * s.resX * U + s.Rnorm * (s.delta / (1 - s.delta)) * xh
        return out * s.nQ * SAFE


# ---- check against the float64 matrices of mode_second ------------------------------------------------------------------------------------

def import_ms(JF, MF):
    sys.argv = ["mode_cut_ball.py", "--direct", f"--Jf={JF}", f"--Mf={MF}"]; sys.path.insert(0, HERE); import mode_second as ms; return ms


def cmd_check(path):
    J, N = int(KW.get("J", 10)), int(KW.get("N", 20)); JF = J + 3; MF = int(KW.get("Mf", 215)); ctx.prec = int(KW.get("prec", 192)); t0 = time.time()
    F = Fields(path, JF, MF); say(f"fields J<={JF}: {time.time() - t0:.1f} s"); H = Head(F, J, N)
    if MUT == "dropentry": H.ent.remove((J + 1 + J - 1, J))                 # the entry k_(J-1) <- h_J left out
    say(f"head n={H.n}, {len(H.ent)} entries, {len(H.nus)} harmonics: {time.time() - t0:.1f} s")
    ms = import_ms(JF, MF); Ff = ms.fld(path); Lam = ms.lam_nu(Ff, J, N); n = J + 1; worst = 0.0; bad = 0; rad = 0.0
    for e, (i, k) in enumerate(H.ent):
        r, j = divmod(i, n); c, jp = divmod(k, n)
        for q, nu in enumerate(H.nus):
            x = H.St[e, q]; sc = (float(H.scale[c * n + jp].mid()) / float(H.scale[r * n + j].mid())); y = Lam[r, c, j, jp, nu + N] * sc
            dd = abs(complex(float(x.real.mid()), float(x.imag.mid())) - y); worst = max(worst, dd / max(abs(y), 1e-300) if abs(y) > 1e-12 else 0.0); rad = max(rad, float(x.real.rad()), float(x.imag.rad()))
            if dd > 1e-9 * max(abs(y), 1e-30) + 1e-22: bad += 1
    nz = sum(1 for r_ in range(2) for c_ in range(2) for j in range(n) for jp in range(n) if np.abs(Lam[r_, c_, j, jp]).max() > 0)
    ok = bad == 0 and nz == len(H.ent)
    say(f"entries {len(H.ent)} (float64 nonzero {nz}); relative difference to float64 {worst:.1e} (entries above 1e-12), {bad} out of tolerance; max ball radius {rad:.1e}")
    say(("PASS" if ok else "FAIL") + " check" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


# ---- the log norm of the whole system on whole cells, in balls ------------------------------------------------------------------------------

def lmax_up(H, Vg=None):
    """(upper, lower) float64 bounds of lambda_max of the Hermitian acb_mat H (its true matrices are Hermitian), from a float64 eigenvector guess V (unitary to 1e-15): with Z = V^H, G = Z V - 1 (ball), delta = |G|_F < 1 and
    B = Z H V (ball): V^H V = 1 + G so H = S^H B S, S = V^-1 with squared singular values in [1/(1 + delta), 1/(1 - delta)] (Ostrowski), and lambda_max(B) <= max_i B_ii + |B - diag B|_2 (Weyl).  Hence
    lambda_max(H) <= l/(1 - delta) if l = that bound > 0, else l/(1 + delta).  Lower: the Rayleigh quotient of column i, B_ii/(1 +- delta)"""
    n = H.nrows(); Hf = mid_np(H); Hf = (Hf + Hf.conj().T) / 2; w, V = np.linalg.eigh(Hf) if Vg is None else (None, Vg); Vm = from_np(V); Z = Vm.conjugate().transpose()
    G = Z * Vm - eye(n); delta = fro_up(G)
    if not delta < 0.1: raise RuntimeError(f"eigenvector guess not unitary enough: {delta:.1e}")
    B = Z * (H * Vm); E = B.entries(); dg = [E[i * n + i].real for i in range(n)]; top = max(range(n), key=lambda i: float(dg[i].mid())); Bo = B - acb_mat(n, n, [E[i] if i // n == i % n else acb(0) for i in range(n * n)])
    l = max(fup(x) for x in dg) + norm2_up(Bo); up = l / (1 - delta) if l > 0 else l / (1 + delta); b0 = flo(dg[top]); low = b0 / (1 + delta) if b0 > 0 else b0 / (1 - delta)
    return up * SAFE if up > 0 else up / SAFE, low, V


class ProfileBall:
    """mode_tail.profile_mu in balls: the head H (exact block of the whole system, Head with the harmonics <= NUC) gives the Hermitian part of the weighted matrix at the centre of each of the nth cells in theta; the
    float64 majorants of mode_tail (tails = (Dl, d, mono), allow = (constant part, L2)) are inputs.  A cell's mu = lam1 + allowance, lam1 the largest eigenvalue of H + diag(Dl)/(l - d) with l a lower bound of
    lambda_max(H) (the Schur step needs only l <= lambda_max(H)), the allowance al = allow0 + h/2 (nd + h/2 L2) with nd from the ball derivative (sqrt of the largest row and column sums of the moduli)"""
    def __init__(s, Hd, om_lo, nth, Jc, a0, a1, tails, allow, Jlist):
        s.H, s.om, s.nth, s.Jc, s.a0, s.a1, s.tails, s.allow, s.Jlist = Hd, om_lo, nth, Jc, a0, a1, tails, allow, Jlist; n = Hd.n; nh = n // 2; s.lay = np.concatenate([np.arange(nh), np.arange(nh)]); s.ph = np.minimum(s.lay, Jc)
        s.h = arb.pi() / nth
    def cell(s, k):
        Hd = s.H; n = Hd.n; I = acb(0, 1); th = s.h * (arb(k) + arb(0.5)); adot = (arb(s.a1) - arb(s.a0)) / arb.pi(); ak = arb(s.a0) + adot * th; hf = math.pi / s.nth * (1 + 1e-12)
        ph = acb_mat(len(Hd.nus), 2, [x for nu in Hd.nus for x in ((I * nu * th).exp() / s.om, (I * nu * th).exp() * (I * nu) / s.om)]); PA = Hd.St * ph; dmax = int(s.ph.max() - s.ph.min()); Et = {d: (ak * d).exp() for d in range(-dmax, dmax + 1)}
        ent = [acb(0)] * (n * n); dent = [acb(0)] * (n * n)
        for e, (i, j) in enumerate(Hd.ent):
            dj = int(s.ph[i] - s.ph[j]); f = Et[dj]; ent[i * n + j] = PA[e, 0] * f; dent[i * n + j] = PA[e, 1] * f + adot * dj * PA[e, 0] * f
        for i in range(n): ent[i * n + i] = ent[i * n + i] - arb(Hd.D[i]) / s.om
        Aw = acb_mat(n, n, ent); Hm = (Aw + Aw.conjugate().transpose()) * arb(0.5); Hdm = (acb_mat(n, n, dent) + acb_mat(n, n, dent).conjugate().transpose()) * arb(0.5)
        if s.a1 != s.a0:
            dg = [acb(0)] * (n * n)
            for i in range(n): dg[i * n + i] = acb(adot * int(s.ph[i]))
            Hm = Hm + acb_mat(n, n, dg)
        Ha = abs_up(Hdm); nd = math.sqrt(float(Ha.sum(0).max() * Ha.sum(1).max())) * SAFE; al = (s.allow[0] + hf / 2 * (nd + hf / 2 * s.allow[1])) * (1 + 1e-6)
        up0, low0, V = lmax_up(Hm); Dl, d, _ = s.tails
        if low0 > d:
            dl = np.asarray(Dl) / (low0 - d) * SAFE; dg = [acb(0)] * (n * n)
            for i in range(n): dg[i * n + i] = acb(float(dl[i]))
            up1, _, _ = lmax_up(Hm + acb_mat(n, n, dg))
        else: up1 = float("inf")
        res = {"mu": up1 + al}; E = Hm.entries()
        for J in s.Jlist:
            ix = np.where(s.lay <= J)[0]; sub = acb_mat(len(ix), len(ix), [E[i * n + j] for i in ix for j in ix]); res[J] = lmax_up(sub)[0] + al
        return res


def profile_cells(pb, ks):
    ctx.threads = 1; return [(k, pb.cell(k)) for k in ks]


PB = None


def _pc(ks): return profile_cells(PB, ks)


def run_profile(pb, nth, procs):
    global PB; PB = pb; res = {}
    if procs > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(procs) as pool:
            for out in pool.imap_unordered(_pc, [list(range(i, nth, procs * 8))[:] for i in range(procs * 8)]):
                for k, r in out: res[k] = r
    else:
        for k, r in profile_cells(pb, range(nth)): res[k] = r
    assert sorted(res) == list(range(nth)), "the profile's cells do not cover [0, pi]"
    return res


def cmd_profile(path):
    """the cache of mode_cut.py logprofile (same keys, the same hypotheses H2 --abs, H3 --q/--tailmult) with the log norm of the exact block computed in balls (ProfileBall); the majorants of mode_tail are float64.
    --ref=CACHE.npz compares with the float64 profile.  Cells are split over --procs forked processes (fork: python-flint objects are shared copy-on-write)"""
    sys.argv = ["mode_cut.py"] + [f"--{k}={v}" for k, v in KW.items()]; sys.path.insert(0, HERE); import mode_cut as mc
    ms, mt = mc.import_modules(); rho, om, F, MF, JF = mt.load(path); ysum = np.abs(F["Y"]).sum(1); om_lo = om * (1 - 1e-12) - mt.EPS; mc.patch_hypotheses(mt, ysum, om_lo); t0 = time.time(); plain = KW.get("h2", "plain") == "plain"; dom = float(KW.get("abs", 0)); sha, omstr = mc.centre_id(path)
    Js = [int(x) for x in KW.get("Js", "80").split(",")]; Ns = [int(x) for x in KW.get("Ns", "61,71,81,91,101,111,121").split(",")]; af = float(KW.get("af", 0.3)); n = mt.JE + 1; procs = int(KW.get("procs", 1))
    tot, Ym, sto = mt.sequences(F, MF, JF, rho, 0.0, n)[0:3]; Ssig = {sg: mt.sequences(F, MF, JF, rho, sg, n)[2 if plain else 0] for sg in mt.SIGMAS}; Cn, D = mt.head_harmonics(F, mt.JM, mt.NUC); nb = mt.JM + 1
    cutM = mt.block_matrix(*mt.cut_matrix(Ssig, rho, mt.JM, mt.NUC), nb); slk = mc.slack_matrices(mt, sto, rho, nb, MUT)
    slo_all = mc.omega_matrix(mt.block_matrix(*mt.entries(sto, rho, mt.JM), nb), D, np.arange(2 * nb), om_lo, dom) * om_lo if plain else np.zeros((2 * nb, 2 * nb)); Mdiff = cutM + slk + slo_all; nth = mt.NTH; h = math.pi / nth; out = {}
    say(f"float64 majorants {time.time() - t0:.0f} s; slack norm {np.linalg.norm(slk, 2) / om_lo:.2e}, omega part {np.linalg.norm(slo_all, 2) / om_lo:.2e}"); ctx.prec = int(KW.get("pprec", 96)); Fb = Fields(path, mt.JM + 3); Hd = Head(Fb, mt.JM, mt.NUC); say(f"ball exact block: n {Hd.n}, {len(Hd.ent)} entries, {len(Hd.nus)} harmonics ({time.time() - t0:.0f} s)")
    Ym = mt.sequences(F, MF, JF, rho, 0.0, n)[1]; worst = 0.0
    for kk, fb in (("Y", Fb.Y), ("c", Fb.c), ("W", Fb.W), ("Z", Fb.Z), ("G", Fb.G)):                    # mode_tail.sequences assumes the float64 fields are within 1e-10 of the cancellation-free majorant of the true ones
        for j in range(min(JF - 2, Fb.JF - 2) + 1):
            cf = fb[j].coeffs(); cf = cf + [acb(0)] * (2 * MF + 1 - len(cf)); a = np.array([complex(float(x.real.mid()), float(x.imag.mid())) for x in cf]); worst = max(worst, float(np.abs(a - F[kk][j]).max() / max(Ym[kk][j], 1e-300)))
    say(f"float64 fields against the ball fields: largest |difference| / (cancellation-free majorant) {worst:.2e} (mode_tail assumes 1e-10)")
    if not worst < 1e-10: say("FAIL: the float64 fields are not within the rounding that mode_tail.sequences assumes"); return 1
    omb = arb(om_lo)
    def prof(a0, a1, Jc, Jl):
        amin, amax, adot = min(a0, a1), max(a0, a1), (a1 - a0) / math.pi; tails = mt.tail_terms(tot, rho, om_lo, amin, amax, adot, Jc); allow = mt.lipschitz_allow(Cn, D, om_lo, amin, amax, adot, h, Mdiff, Jc)
        pb = ProfileBall(Hd, omb, nth, Jc, a0, a1, tails, allow, Jl); res = run_profile(pb, nth, procs); mu = np.array([res[k]["mu"] for k in range(nth)]); muJ = {J: np.array([res[k][J] for k in range(nth)]) for J in Jl}
        if MUT == "dropcell": mu = mu[:-1]
        return mu, muJ, tails
    mu0, mu0J, _ = prof(0.0, 0.0, mt.JM, Js); out["mu0"] = mu0; say(f"a = 0: I0 = {mu0.sum() * h:.4f}  ({time.time() - t0:.0f} s)")
    for J in Js:
        mu1, _, t1 = prof(0.0, af, J + 1, []); out[f"mu1_{J}"] = mu1; out[f"mu0J_{J}"] = mu0J[J]; ok = bool(t1[2] and t1[1] < 0)
        ix = np.concatenate([np.arange(J + 1), nb + np.arange(J + 1)]); sd = slk[np.ix_(ix, ix)] / om_lo; so = slo_all[np.ix_(ix, ix)] / om_lo; out[f"slk_{J}"] = np.array([np.linalg.norm(sd + so, 2)]); out[f"sl_{J}"] = sd; out[f"slo_{J}"] = so; nd = []
        for N in Ns:
            Bd = mt.block_matrix(*mt.cut_matrix(Ssig, rho, J, N), J + 1) / om_lo; out[f"bd_{J}_{N}"] = Bd; nd.append([N, np.linalg.norm(Bd, 2)])
        out[f"nd_{J}"] = np.array(nd); out[f"ok_{J}"] = np.array([ok]); say(f"J={J}: I1 = {mu1.sum() * h:.3f}, eps_th = {math.exp(-af * (J + 1) + mu1.sum() * h):.3e}, I0J = {mu0J[J].sum() * h:.3f}, tail sound {ok}  ({time.time() - t0:.0f} s)")
    out["meta"] = np.array([af, om, rho, mt.KAPPA, mt.Q, mt.NTH, float(KW.get("abs", 0)), float(KW.get("tailmult", 1))]); out["sha"] = np.array(sha); out["omega_str"] = np.array(omstr); out["h2"] = np.array(KW.get("h2", "plain")); np.savez(KW["out"], **out); dmin = dmax = ""
    if "ref" in KW:
        ref = np.load(KW["ref"]); bad = 0; lo, hi = [], []
        for k in out:
            if k.startswith(("mu", "mu0J")) and k in ref.files:
                r = out[k] - ref[k]; lo.append(r.min()); hi.append(r.max()); say(f"  {k}: ball - float64 from {r.min():.2e} to {r.max():.2e} (|mu| up to {np.abs(ref[k]).max():.2e})"); bad += int(r.min() < -1e-6 * max(1, np.abs(ref[k]).max()))
        dmin, dmax = min(lo), max(hi)
        if bad: say("FAIL: the ball profile is below the float64 one"); return 1
    if "csv" in KW:
        for J in Js: csv_row(KW["csv"], dict(label=KW.get("label", ""), J=J, JM=mt.JM, NUC=mt.NUC, nth=nth, af=af, float_field_ratio=worst, I0=float(out["mu0"].sum() * h), I0J=float(out[f"mu0J_{J}"].sum() * h), I1=float(out[f"mu1_{J}"].sum() * h),
                                              eps_th=math.exp(-af * (J + 1) + float(out[f"mu1_{J}"].sum() * h)) if out[f"mu1_{J}"].sum() * h < 700 else float("inf"), tail_ok=int(out[f"ok_{J}"][0]), ball_minus_float_min=dmin, ball_minus_float_max=dmax, seconds=int(time.time() - t0)))
    return 0


# ---- the cells in s: majorant, rows, eta, column bounds, assembly ---------------------------------------------------------------------------

def cell_F(mu1, af, J, K, hf):
    """sup over each of the K cells of F(s) = exp(-a(s)(J+1) + int_0^s mu), a(s) = af s / pi, from the log-norm cells mu1 (nth of them, a multiple of K; each cell of the K holds whole profile cells)"""
    nth = len(mu1); assert nth % K == 0, "the profile's cells must tile the K cells: nth is a multiple of K"; q = nth // K; Ic = np.concatenate([[0.0], np.cumsum(mu1) * hf])[:-1]; lo = np.arange(nth) * hf
    f = np.exp(-af * lo / math.pi * (J + 1) + Ic + np.maximum(mu1, 0) * hf) * (1 + 1e-8); return f.reshape(K, q).max(1)


def majorant(H, K):
    """Wm >= exp(h |A|) entrywise, |A| = sum_nu |C_nu| / omega + diag D / omega, h = pi / K (the Dyson series): |Phi(s', s)| <= Wm for s' - s <= h.  Computed as a ball exp of the upper bound matrix"""
    n = H.n; Ab = abs_up(H.St).sum(1) * SAFE; Bm = np.zeros((n, n)); 
    for e, (i, j) in enumerate(H.ent): Bm[i, j] += Ab[e]
    Bm[np.arange(n), np.arange(n)] += np.array(H.D, float); hu = fup(arb.pi() / K); omf = flo(H.F.om); Bm = Bm * hu / omf * (1 + 1e-9)
    old = ctx.prec; ctx.prec = 64; W = arb_mat(n, n, [arb(float(x)) for x in Bm.ravel()]).exp(); out = np.array([fup(x) for x in W.entries()]).reshape(n, n) * SAFE; ctx.prec = old; return out


def row_norms(M): A = abs_up(M); return np.sqrt((A * A).sum(1)) * SAFE


def rad_fro(M):
    """float upper bound of the Frobenius norm of the matrix of radii (an entry's error is at most its radius in each part)"""
    t = 0.0
    for x in M.entries(): a, b = fup(x.real.rad()), fup(x.imag.rad()); t += a * a + b * b
    return math.sqrt(t) * SAFE


_ST = {}


def stage_chain(d, K):
    """the forward chain Phi(s_k, 0) of the stored steps: row norms (K + 1, n), the monodromy ball (written to d/M.txt) and its radius"""
    ctx.prec = PREC; Phi = None; rows = []
    for k in range(K):
        S = load_mat(step_path(d, k)); Phi = S if Phi is None else S * Phi
        if k == 0: rows.append(np.ones(S.nrows())); rows.append(row_norms(Phi))
        else: rows.append(row_norms(Phi))
    dump_mat(Phi, os.path.join(d, "M.txt")); np.savez(os.path.join(d, "rows.npz"), rows=np.array(rows), radM=rad_fro(Phi)); return np.array(rows), Phi


def _eta_worker(a):
    global _ST
    d, K, ks, L, wl, wrest, b, h, Fc, I0J = a; ctx.prec = 64; ctx.threads = 1; P = _ST["P"]; n = P[0].nrows(); en = np.zeros(K + 1); ew = math.exp(I0J)
    for k in ks:
        Y = acb_mat(n, len(L), [acb(1) if i == L[c] else acb(0) for i in range(n) for c in range(len(L))])
        for m in range(k + 1, K + 1):
            en[m] += b * h * Fc[k] * (float(wl @ (np.sqrt((abs_up(Y) ** 2).sum(0)) * SAFE)) + ew * wrest)
            if m < K: Y = P[m] * Y
    return en


def stage_eta(H, d, K, Wm, J, b, Fc, I0J, procs, nL=8):
    """eta nodes of mode_cut.eta_nodes: en[m] = sum_(k < m) b h Fc[k] (wl . |Phi(s_m, s_(k+1)) columns| + e^I0J |wk[rest]|), the columns of the top nL layers of both types by balls (precision 64), the rest by e^I0J"""
    global _ST
    n = H.n; nh = n // 2; kJ = nh + J; wk = Wm[:, kJ]; L = [nh - nL + i for i in range(nL)] + [nh + nh - nL + i for i in range(nL)]; rest = np.ones(n, bool); rest[L] = False; wl = wk[L]; wrest = float(np.linalg.norm(wk[rest])) * SAFE; h = math.pi / K * (1 + 1e-12)
    ctx.prec = 64; _ST["P"] = [load_mat(step_path(d, k)) for k in range(K)]; ks = list(range(K)); args = [(d, K, ks[i::procs], L, wl, wrest, b, h, Fc, I0J) for i in range(procs)]
    if procs > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(procs) as pool: res = pool.map(_eta_worker, args)
    else: res = [_eta_worker(args[0])]
    en = sum(res); _ST.clear(); ctx.prec = PREC; return en * SAFE


def _cell_worker(a):
    d, K, k0, k1 = a; ctx.prec = PREC; ctx.threads = 1; R = _ST["R"]; Psi = None
    for k in range(K - 1, k1 - 1, -1):
        S = load_mat(step_path(d, k)); Psi = S if Psi is None else Psi * S
    n = R.n
    if Psi is None: Psi = eye(n)
    out = np.zeros((k1 - k0, n)); t0 = time.time()
    for k in range(k1 - 1, k0 - 1, -1):
        out[k - k0] = R.apply(Psi); S = load_mat(step_path(d, k)); Psi = Psi * S
        if (k1 - 1 - k) % 8 == 7: say(f"    cells {k1 - 1 - k + 1}/{k1 - k0} of [{k0}, {k1})  {time.time() - t0:.0f} s")
    np.savez(os.path.join(d, f"cb_{k0:04d}_{k1:04d}.npz"), cb=out); return k0, out


def stage_cells(R, d, K, procs):
    """cb[k] = column bounds of R Psi(s_(k+1)) for the K cells, in ranges per process (files cb_k0_k1.npz are reused when present)"""
    global _ST
    _ST["R"] = R; n = R.n; cuts = [round(i * K / (procs * 2)) for i in range(procs * 2 + 1)]; todo = []; cb = np.zeros((K, n))
    for a, b in zip(cuts[:-1], cuts[1:]):
        f = os.path.join(d, f"cb_{a:04d}_{b:04d}.npz")
        if os.path.exists(f): cb[a:b] = np.load(f)["cb"]
        else: todo.append((d, K, a, b))
    if todo:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(procs) as pool:
            for k0, out in pool.imap_unordered(_cell_worker, todo): cb[k0:k0 + len(out)] = out
    _ST.clear(); return cb


def assemble(cb, rows, en, Wm, Fc, pj, N, J, K, b, eps_num, Rnorm, r_lo, I0, mutate=""):
    """the left side of (**) from the column bounds, as mode_cut.core"""
    n = cb.shape[1]; nh = n // 2; kJ = nh + J; h = math.pi / K * (1 + 1e-12); wk = Wm[:, kJ]; I0J = pj["I0J"]; eta = en + math.exp(I0J + I0) * math.pi * (pj["nd"][N] + pj["slk"]) * SAFE
    a1 = aD = aT = aO = 0.0; cap = math.exp(I0)
    for k in range(K - 1, -1, -1):
        c = (cb[k] @ Wm) * SAFE; cg = float(cb[k] @ wk) * SAFE; a1 += b * h * cg * Fc[k]
        cell = np.minimum((Wm @ (rows[k] + eta[k])) * SAFE + b * h * Fc[k] * wk, cap)
        aT += h * float(c @ ((pj["sl"] @ cell) * SAFE)); aD += h * float(c @ ((pj["bd"][N] @ cell) * SAFE))
        if MUT != "noomega": aO += h * float(c @ ((pj["slo"] @ cell) * SAFE))
    if mutate == "nosuper": a1 = 0.0
    a1, aD, aT, aO = a1 * SAFE, aD * SAFE, aT * SAFE, aO * SAFE; anum = Rnorm * eps_num * SAFE; af = float(pj["af"]); I1 = float(pj["mu1"].sum() * math.pi / len(pj["mu1"])); eth = math.exp(-af * (J + 1) + I1) * (1 + 1e-8)
    a21 = a22 = eth / r_lo; a11 = a1 + aD + aT + aO + anum; lhs = a11 + a11 * a21 / (1 - a22) if a22 < 1 else float("inf")
    return dict(a1=a1, aD=aD, adat=aT, aom=aO, anum=anum, eps_th=eth, lhs=lhs * SAFE, eta=float(eta.max()))


def profile_of(prof, J, N):
    """the cached log-norm arrays of one head (mode_cut.profile_of) with the integrals rounded outward"""
    hf = math.pi / len(prof[f"mu1_{J}"]); nd = dict((int(a), float(b)) for a, b in prof[f"nd_{J}"]); up8 = 1 + 1e-8
    return dict(mu1=prof[f"mu1_{J}"], af=float(prof["meta"][0]), I0J=float(prof[f"mu0J_{J}"].sum() * hf) * up8 + 1e-12, I0=float(prof["mu0"].sum() * hf) * up8 + 1e-12, slk=float(prof[f"slk_{J}"][0]) * (1 + 1e-6), nd={k: v * (1 + 1e-6) for k, v in nd.items()},
                sl=prof[f"sl_{J}"] * (1 + 1e-6), slo=(prof[f"slo_{J}"] if f"slo_{J}" in prof.files else np.zeros_like(prof[f"sl_{J}"])) * (1 + 1e-6), bd={N: prof[f"bd_{J}_{N}"] * (1 + 1e-6)}, tail_ok=bool(prof[f"ok_{J}"][0]))


def verdict(res, sd, want):
    parts = {k: res[k] for k in ("a1", "aD", "adat", "aom", "anum")}
    if res["lhs"] < 1 and (want is None or sd == want): return f"CLOSES: left side {res['lhs']:.3e} < 1, so the whole system has exactly {sd} multipliers outside the circle (the head's count)"
    if not res["lhs"] < 1: big = max(parts, key=parts.get); return f"FAILS: left side {res['lhs']:.3e} >= 1; the largest part is {big} = {parts[big]:.3e} (parts: " + ", ".join(f"{k} {v:.2e}" for k, v in parts.items()) + f", eps_th {res['eps_th']:.2e})"
    return f"COUNT: the head has {sd} multipliers outside the circle, not the {want} wanted"


def csv_row(path, row):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        if new: w.writerow(list(row.keys()))
        w.writerow([(f"{v:.6e}" if isinstance(v, float) else v) for v in row.values()])


def finish(label, path_centre, J, N, K, m, procs, R, res, radM, rem, t0, verdict_s, want, extra=None):
    row = dict(label=label, J=J, N=N, K=K, m=m, prec=PREC, procs=procs, sd=R.sd, K0=R.K0, theta=R.theta, a1=res["a1"], aD=res["aD"], adat=res["adat"], aom=res["aom"], anum=res["anum"], eps_th=res["eps_th"], lhs=res["lhs"], Rnorm=R.Rnorm, epsQ=R.epsQ, radM=radM,
               taylor_rem=rem, eta=res["eta"], closes=int(res["lhs"] < 1 and (want is None or R.sd == want)), seconds=int(time.time() - t0))
    if extra: row.update(extra)
    if "csv" in KW: csv_row(KW["csv"], row)
    return row


def solve_head(H, pj, N, J, K, m, d, procs, b, r, want, t0, label):
    """steps, chain, verified Schur form, majorant, eta, column bounds, assembly for the head H with the profile pj; b = the entry of Lemma 1 (float upper bound), r the circle (arb).  Returns the CSV row and the verdict"""
    rem = make_steps(H, K, m, d, procs); ctx.prec = PREC
    if os.path.exists(os.path.join(d, "rows.npz")) and os.path.exists(os.path.join(d, "M.txt")): rows = np.load(os.path.join(d, "rows.npz"))["rows"]; M = load_mat(os.path.join(d, "M.txt"))
    else: rows, M = stage_chain(d, K)
    radM = float(np.load(os.path.join(d, "rows.npz"))["radM"]); say(f"chain: monodromy radius (Frobenius, upper) {radM:.2e}  ({time.time() - t0:.0f} s)"); rl = flo(r); R = BallResolvent(M.mid(), r); say(f"  ({time.time() - t0:.0f} s)")
    eps_num = radM + R.epsQ; hf = math.pi / len(pj["mu1"]); Fc = cell_F(pj["mu1"], pj["af"], J, K, hf); Wm = majorant(H, K); ef = os.path.join(d, "eta.npz")
    import hashlib; fp = hashlib.sha256(np.ascontiguousarray(Fc).tobytes() + repr((pj["I0J"], J, K, b)).encode()).hexdigest()
    if os.path.exists(ef) and "fp" in np.load(ef).files and str(np.load(ef)["fp"]) == fp: en = np.load(ef)["en"]
    else: en = stage_eta(H, d, K, Wm, J, b, Fc, pj["I0J"], procs); np.savez(ef, en=en, fp=np.array(fp))
    say(f"eta nodes up to {en.max():.2e}  ({time.time() - t0:.0f} s)"); cb = stage_cells(R, d, K, procs); say(f"column bounds done  ({time.time() - t0:.0f} s)")
    res = assemble(cb, rows, en, Wm, Fc, pj, N, J, K, b, eps_num, R.Rnorm, rl, pj["I0"], MUT); vs = verdict(res, R.sd, want); say(vs)
    row = finish(label, None, J, N, K, m, procs, R, res, radM, rem, t0, vs, want); say(" ".join(f"{k}={v:.3e}" if isinstance(v, float) else f"{k}={v}" for k, v in row.items())); return row, vs, R


def provenance(path, d, J, N, K, m, prof):
    """the cache and the step directory must belong to this centre: returns the message of a refusal, or None (and writes d/provenance.json when the directory is new).  The cache carries the sha256 of the centre
    file and its omega string (profile writes them); the directory carries the same with (J, N, K, m, prec, sprec).  --adopt=1 writes the file for a directory made before this check existed (the caller
    states that its steps are of this centre).  --mutate=nocheck skips every comparison"""
    import hashlib
    if MUT == "nocheck": return None
    sha, om = mc_centre_id(path)
    if "sha" not in prof.files or "omega_str" not in prof.files: return "the cache has no centre id (made before the slack fix of F1/F3): rerun profile"
    if str(prof["sha"]) != sha: return f"the cache is for another centre file (sha256 {str(prof['sha'])[:12]}, this one {sha[:12]})"
    if str(prof["omega_str"]) != om: return f"the cache is for another omega ({prof['omega_str']}, this one {om})"
    want = dict(sha=sha, omega=om, J=J, N=N, K=K, m=m, prec=PREC, sprec=SPREC); f = os.path.join(d, "provenance.json")
    if os.path.exists(f):
        got = json.load(open(f))
        for k, v in want.items():
            if got.get(k) != v: return f"the step directory {d} was made with {k} = {got.get(k)}, this run has {v}"
    elif os.path.exists(step_path(d, 0)) and "adopt" not in KW: return f"the step directory {d} has steps and no provenance.json: pass --adopt=1 to state that they are of this centre and (J, N, K, m, prec, sprec)"
    else:
        os.makedirs(d, exist_ok=True); json.dump(want, open(f, "w"))
    return None


def mc_centre_id(path):
    sys.path.insert(0, HERE); import mode_cut as mc; return mc.centre_id(path)


def cmd_run(path):
    """the whole of (**) for one head of the centre: steps (resumable, in --dir), chain, verified Schur form, majorant, eta, column bounds (resumable), assembly.  Exit 0 when the left side is below 1 and the count is --want (default: any).
    The cache and the directory are checked against the centre first (provenance); --verify=1 stops after that check (exit 0 when it passes, 1 when it refuses)"""
    J, N, K, m = int(KW["J"]), int(KW["N"]), int(KW["K"]), int(KW["m"]); d = KW["dir"]; procs = int(KW.get("procs", 1)); want = int(KW["want"]) if "want" in KW else None; t0 = time.time(); ctx.prec = PREC; prof = np.load(KW["cache"])
    bad = provenance(path, d, J, N, K, m, prof)
    if bad: say("REFUSED: " + bad); return 1
    if "verify" in KW: say("provenance ok: the cache and the directory belong to this centre"); return 0
    pj = profile_of(prof, J, N)
    if not pj["tail_ok"]: say("FAIL: the tail of the profile is not sound (tail_ok False)"); return 1
    os.makedirs(d, exist_ok=True); H = build_head(path, J, N); om, r = omega_r(path); b = fup((arb(2 * (J + 1)) / H.F.rho).sqrt() / om)
    row, vs, R = solve_head(H, pj, N, J, K, m, d, procs, b, r, want, t0, KW.get("label", "")); return 0 if row["closes"] else 1


def omega_r(path):
    d = json.load(open(path)); om = arb(d["omega"]); return om, (-arb("0.1") * arb.pi() / om).exp()


def load_chain(d, K, upto=None):
    """the monodromy ball of the K stored steps of directory d"""
    M = None
    for k in range(K if upto is None else upto):
        S = load_mat(step_path(d, k)); M = S if M is None else S * M
    return M


def cmd_rescheck(path):
    """Lemma 4 against sampling: for columns x of Psi(s_k) (products of the last steps, k = K-1, K-2, K-10, K-40, K/2) and the whole matrix, the ball bounds of sup_z |R(z) x| and |R| are at least the maximum over 96 values of z
    of the float64 solve (and, with --tight=F, within a factor F of it where that maximum exceeds 1e-8).  --mutate=halve halves the bounds (exit 1)"""
    d = KW["dir"]; K = int(KW["K"]); ctx.prec = PREC; om, r = omega_r(path); M = load_chain(d, K).mid(); R = BallResolvent(M, r); n = M.nrows(); Mf = mid_np(M); zs = float(r.mid()) * np.exp(2j * np.pi * (np.arange(96) + 0.5) / 96)
    Ls = [np.linalg.inv(z * np.eye(n) - Mf) for z in zs]; ok = True; sh = 0.5 if MUT == "halve" else 1.0; nh = n // 2; tight = float(KW.get("tight", 0))
    for k in (K - 1, K - 2, K - 10, K - 40, K // 2):
        Psi = None
        for kk in range(K - 1, k - 1, -1):
            S = load_mat(step_path(d, kk)); Psi = S if Psi is None else Psi * S
        cols = sorted(set(list(range(nh - 4, nh)) + list(range(2 * nh - 4, 2 * nh)) + list(range(0, nh - 4, max(1, nh // 8)))))
        X = acb_mat(n, len(cols), [Psi[i, c] for i in range(n) for c in cols]); b = sh * R.apply(X); Xf = mid_np(X); t = np.max([np.linalg.norm(Li @ Xf, axis=0) for Li in Ls], axis=0); sig = t > 1e-8
        good = bool(np.all(b >= t * 0.999)) and (not tight or not sig.any() or bool(np.all(b[sig] <= tight * t[sig]))); ok &= good
        say(f"  node {k}: {sig.sum()} of {len(cols)} columns above 1e-8, bound / sampled from {(b / np.maximum(t, 1e-300)).min():.2f} to {(b[sig] / t[sig]).max() if sig.any() else 0:.2f}  {'ok' if good else 'FAIL'}")
    tn = max(np.linalg.norm(Li, 2) for Li in Ls[::6]); bn = sh * R.Rnorm; good = bn >= 0.999 * tn and (not tight or bn <= tight * tn); ok &= good
    say(f"  |R|: bound {bn:.3e}, sampled (16 of 96 values of z) {tn:.3e}  {'ok' if good else 'FAIL'}"); say(("PASS" if ok else "FAIL") + " rescheck" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


# ---- controls and the planted end-to-end case -------------------------------------------------------------------------------------------------

def cmd_resolv(path):
    """Lemma 4 at size: the verified Schur form and the resolvent bounds of BallResolvent for the float64 Magnus monodromy of mode_cut.py (head --J, --N, K = 400; the float64 matrix is taken as an exact one), against
    mode_cut.Resolvent on the same matrix: the count, K0, |R| and the bound of sup|R e_c| for four columns.  The ball bounds must be at or above the float64 ones (tolerance 1e-3).  --csv appends a row"""
    J, N = int(KW["J"]), int(KW["N"]); sys.argv = ["mode_cut.py", f"--Nmax={N}"]; sys.path.insert(0, HERE); import mode_cut as mc
    ms, mt = mc.import_modules(); F = ms.fld(path); om = F["om"]; rf = math.exp(-0.1 * math.pi / om); t0 = time.time(); Cm, Dm, s_ = mc.head_matrices(ms, F, J, N); C, D, M, P = mc.head_data(ms, F, Cm, Dm, J, N, J, N, 400)
    ctx.prec = PREC; omb, rb = omega_r(path); t1 = time.time(); R = BallResolvent(from_np(M), rb); tb = time.time() - t1; Rf = mc.Resolvent(M, rf); n = M.shape[0]; cols = [J + 1 + J, 0, J // 2, n // 2 - 1]
    t2 = time.time(); cb = R.apply(from_np(np.eye(n)[:, cols])); ta = time.time() - t2; cf = Rf.apply(np.eye(n)[:, cols]); ok = bool(R.sd == Rf.sd and R.K0 == Rf.K0 and R.Rnorm >= Rf.Rnorm * 0.999 and np.all(cb >= cf * 0.999)); t3 = time.time(); R.apply(from_np(np.eye(n))); tc = time.time() - t3
    say(f"J={J} N={N}: outside {R.sd} (float64 {Rf.sd}), K0 {R.K0} ({Rf.K0}), |R| {R.Rnorm:.4e} ({Rf.Rnorm:.4e}), columns {np.array2string(cb, precision=4)} ({np.array2string(cf, precision=4)}); build {tb:.0f} s, one cell (n columns) {tc:.1f} s")
    if "csv" in KW: csv_row(KW["csv"], dict(J=J, N=N, sd=R.sd, K0=R.K0, theta=R.theta, R22=R.R22, Rnorm=R.Rnorm, Rnorm_float64=Rf.Rnorm, first_cb=float(cb[0]), first_cb_float64=float(cf[0]), epsQ=R.epsQ, delta=R.delta, build_seconds=tb, cell_seconds=tc, peak_gb=peak_gb()[0]))
    say(("PASS" if ok else "FAIL") + " resolv"); return 0 if ok else 1


def cmd_rem(path):
    """the remainder bound of Lemma T per step for a head, over K and the order m (to choose them), and the monodromy radius it implies with the measured amplification --amp (default 2e7)"""
    J, N = int(KW["J"]), int(KW["N"]); ctx.prec = PREC; H = build_head(path, J, N); nrm = harmonic_norms(H); amp = float(KW.get("amp", 2e7)); say(f"J={J} N={N}: remainder bound per step (rho = c h chosen), and amp x bound")
    for K in (192, 256, 320, 400):
        h = float(arb.pi() / K) * (1 + 1e-15); say(f"  K={K}: " + "  ".join(f"m={m}: {remainder_lemma(H, h, m, nrm)[0]:.1e}" for m in (30, 36, 42, 48, 54, 60)))
    return 0


def cmd_taylor(path):
    """the remainder lemma against a longer order: for a few steps k, the order-m ball (with the remainder of Lemma T) must overlap the ball of order --mh (default m + 14).  --mutate=norem sets the remainder of the low order to 0:
    with an order too low to be exact the two balls are disjoint (exit 1)"""
    J, N, K, m = int(KW.get("J", 8)), int(KW.get("N", 30)), int(KW.get("K", 64)), int(KW.get("m", 12)); mh = int(KW.get("mh", m + 14)); ctx.prec = PREC; H = build_head(path, J, N); ok = True
    for k in ([int(x) for x in KW["ks"].split(",")] if "ks" in KW else (0, K // 2, K - 1)):
        lo = taylor_step(H, k, K, m); mut = MUT; hi = taylor_step(H, k, K, mh) if MUT != "norem" else None
        if hi is None:
            globals()["MUT"] = ""; hi = taylor_step(H, k, K, mh); globals()["MUT"] = mut
        good = lo.overlaps(hi); ok &= good; d = float(max(abs(a - b).upper() for a, b in zip(lo.entries()[:400], hi.entries()[:400]))); rl = max(fup(x.real.rad()) for x in lo.entries()[:400]); rh = max(fup(x.real.rad()) for x in hi.entries()[:400])
        say(f"  step {k}: order {m} (radius {rl:.1e}) against order {mh} (radius {rh:.1e}): largest difference of the first 400 entries {d:.1e}  {'overlap' if good else 'DISJOINT'}")
    say(("PASS" if ok else "FAIL") + " taylor" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_plant(path):
    """a planted change of the head that moves a multiplier across the circle (mode_cut.cmd_plant): E0 = the rank-one smallest change that puts an eigenvalue of M^ on the circle |z| = r; at 0.5, 1, 1.5, -1.5 times it the float64 count
    outside is compared with the ball bound b of sup_z |R E| (the sum of squares of the column bounds); b must be >= the true sup |R E| (96 z) and >= 1 wherever the count moved.  --dir/--K the head's steps"""
    d = KW["dir"]; K = int(KW["K"]); ctx.prec = PREC; om, r = omega_r(path); M = load_chain(d, K).mid(); R = BallResolvent(M, r); n = M.nrows(); Mf = mid_np(M); rf = float(r.mid()); I = np.eye(n)
    f = lambda t: np.linalg.svd(rf * np.exp(1j * t) * I - Mf, compute_uv=False)[-1]; ts = np.linspace(0, 2 * np.pi, 361); t = ts[int(np.argmin([f(x) for x in ts]))]
    for step in (2e-3, 2e-4, 2e-5, 2e-6):
        g = t + np.linspace(-10, 10, 21) * step; t = g[int(np.argmin([f(x) for x in g]))]
    U, S, V = np.linalg.svd(rf * np.exp(1j * t) * I - Mf); E0 = S[-1] * np.outer(U[:, -1], V[-1, :]); count = lambda X: int((np.abs(np.linalg.eigvals(X)) > rf).sum())
    say(f"smallest change reaching the circle: {S[-1]:.3e}; multipliers outside {count(Mf)}"); ok = True; zs = rf * np.exp(2j * np.pi * (np.arange(96) + 0.5) / 96); cb = R.apply(from_np(E0)); base = count(Mf)
    for fac in (0.5, 1.0, 1.5, -1.5):
        b = abs(fac) * float(np.sqrt((cb ** 2).sum())); c = count(Mf + fac * E0); moved = c != base; tr = max(np.linalg.norm(np.linalg.solve(z * I - Mf, fac * E0), 2) for z in zs); refused = b >= 1.0; good = (refused or not moved) and b >= tr * 0.999
        if abs(fac) >= 1.0: good &= refused
        ok &= good; say(f"  planted {fac:+.1f} x the change: outside {c} (unplanted {base}), true sup|R E| >= {tr:.2e}, bound {b:.2e}: {'refused' if refused else 'accepted'}  {'ok' if good else 'FAIL'}")
    say(("PASS" if ok else "FAIL") + " plant" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_planted(_=None):
    """a planted system with the real structure (mode_cut.planted: L layers, up-couplings, the one down entry k_J <- h_(J+1) of size beta, harmonics 0, +-2, +-4) proved end to end in balls: the profile of the whole system
    (ProfileBall, no tail), the head's enclosed propagator, the verified Schur form, the column bounds, the assembly; the count of the whole system (float64 DOP853, independent of everything above) is compared with the head's.
    Exit 0 when the claim (left side < 1 => equal counts) is consistent with the truth and --expect (close | refuse) holds.  --mutate=nosuper drops the entry's term, dropcell drops one cell of the profile"""
    sys.argv = ["mode_cut.py"]; sys.path.insert(0, HERE); import mode_cut as mc
    ms, mt = mc.import_modules(); L, J, K, m = int(KW.get("L", 24)), int(KW.get("J", 12)), int(KW.get("K", 64)), int(KW.get("m", 24)); beta = float(KW.get("beta", 0.05)); seed = int(KW.get("seed", 3)); rf = float(KW.get("r", 0.45)); af = float(KW.get("af", 0.6))
    nth = int(KW.get("nth", 2 * K)); procs = int(KW.get("procs", 1)); d = KW.get("dir", "/tmp/planted"); os.makedirs(d, exist_ok=True); t0 = time.time(); ctx.prec = PREC
    C, D, om, L = mc.planted(L=L, seed=seed, beta=beta, q=float(KW.get("q", 0.25))); nus = np.arange(-4, 5); n = 2 * L; Hf = Head.from_arrays(C, D, om, nus, L - 1, L); Hh = Head.from_arrays(C, D, om, nus, J, L); h = math.pi / nth; z = np.zeros(n); Z0 = np.zeros((n, n)); tails = (z, -1e9, True)
    def prof(a0, a1, Jc, Jl):
        amin, amax, adot = min(a0, a1), max(a0, a1), (a1 - a0) / math.pi; allow = mt.lipschitz_allow(C, D, om, amin, amax, adot, h, Z0, Jc); res = run_profile(ProfileBall(Hf, arb(om), nth, Jc, a0, a1, tails, allow, Jl), nth, procs)
        mu = np.array([res[k]["mu"] for k in range(nth)]); muJ = {j: np.array([res[k][j] for k in range(nth)]) for j in Jl}
        if MUT == "dropcell": mu = mu[:-1]
        assert len(mu) == nth, "the profile's cells do not cover [0, pi]"; return mu, muJ
    mu0, mu0J = prof(0.0, 0.0, L, [J]); mu1, _ = prof(0.0, af, J + 1, []); up8 = 1 + 1e-8; nh = J + 1
    pj = dict(mu1=mu1, af=af, I0J=float(mu0J[J].sum() * h) * up8 + 1e-12, I0=float(mu0.sum() * h) * up8 + 1e-12, slk=0.0, nd={0: 0.0}, sl=np.zeros((2 * nh, 2 * nh)), bd={0: np.zeros((2 * nh, 2 * nh))}, tail_ok=True, slo=np.zeros((2 * nh, 2 * nh)))
    eps_om = float(KW.get("domega", 0))
    if eps_om:
        ixh = np.concatenate([np.arange(J + 1), L + np.arange(J + 1)]); Bm = (np.abs(C).sum(0) + np.diag(D))[np.ix_(ixh, ixh)]; pj["slo"] = Bm * (eps_om / (om * (1 + eps_om))) * (1 + 1e-9); pj["slk"] = float(np.linalg.norm(pj["slo"], 2))
    say(f"planted L={L} J={J} beta={beta}: profile done, I0 {pj['I0']:.3f}, I0J {pj['I0J']:.3f} ({time.time() - t0:.0f} s)"); b = fup(arb(abs(C[4, L + J, J + 1])) / arb(om)); r = arb(rf)
    row, vs, R = solve_head(Hh, pj, 0, J, K, m, d, procs, b, r, None, t0, KW.get("label", "planted"))
    Mf = mc.exact_monodromy(mc.A_of(C, D, om), n); whole = int((np.abs(np.linalg.eigvals(Mf)) > rf).sum()); claim = bool(row["closes"]); consistent = (not claim) or whole == R.sd; ok = consistent
    ix = np.concatenate([np.arange(J + 1), L + np.arange(J + 1)]); Mj = mid_np(load_mat(os.path.join(d, "M.txt"))); E = Mf.copy(); E[np.ix_(ix, ix)] -= Mj; Ehh = E[np.ix_(ix, ix)]; M0 = np.zeros((n, n), complex); M0[np.ix_(ix, ix)] = Mj
    zs = rf * np.exp(2j * np.pi * (np.arange(48) + 0.5) / 48); sup_hh = max(np.linalg.norm(np.linalg.solve(z * np.eye(2 * (J + 1)) - Mj, Ehh), 2) for z in zs); sup_all = max(np.linalg.norm(np.linalg.solve(z * np.eye(n) - M0, E), 2) for z in zs)
    ok &= (row["a1"] + row["anum"]) >= sup_hh * 0.999 and (row["lhs"] >= sup_all * 0.999 or row["lhs"] == float("inf")); say(f"true sup|R E_hh| {sup_hh:.3e} <= bound a1 + a_num {row['a1'] + row['anum']:.3e}; true sup|(z - M0)^-1 E| {sup_all:.3e} <= left side {row['lhs']:.3e}")
    if eps_om:
        Mf2 = mc.exact_monodromy(mc.A_of(C, D, om * (1 + eps_om)), n); dO = (Mf2 - Mf)[np.ix_(ix, ix)]; sup_om = max(np.linalg.norm(np.linalg.solve(z * np.eye(2 * (J + 1)) - Mj, dO), 2) for z in zs); good = row["aom"] >= sup_om * 0.999; ok &= good
        say(f"omega changed by {eps_om:g} relative: true sup|R (M'_hh - M_hh)| {sup_om:.3e} <= a_om {row['aom']:.3e}: {'ok' if good else 'BELOW'}")
    say(f"head outside {R.sd}, whole system outside {whole} (float64, DOP853): claim {'count equal' if claim else 'refused'}; {'consistent' if consistent else 'INCONSISTENT'}"); say(("PASS" if ok else "FAIL") + " planted" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_controls(path):
    """every check on a small head and its planted mutation: the plain command exits 0, the mutated one exits 1.  Writes steps into --work (default /tmp/mcb_controls).  Exit 0 when all of them behave"""
    import subprocess; w = KW.get("work", "/tmp/mcb_controls"); os.makedirs(w, exist_ok=True); me = os.path.abspath(__file__); K = 64
    def run(args):
        r = subprocess.run([sys.executable, me] + args, capture_output=True, text=True); last = (r.stdout.strip().splitlines() or [r.stderr.strip().splitlines()[-1] if r.stderr.strip() else ""])[-1]; return r.returncode, last
    rc, last = run(["prop", path, "--J=8", "--N=30", f"--K={K}", "--m=30", "--prec=128", f"--out={w}/s8"]); say(f"setup prop J=8 N=30 K={K} m=30: exit {rc}: {last}")
    if rc: return 1
    cases = [("check", ["check", path, "--J=8", "--N=20"], 0), ("check --mutate=dropentry", ["check", path, "--J=8", "--N=20", "--mutate=dropentry"], 1),
             ("taylor", ["taylor", path, "--J=8", "--N=30", f"--K={K}", "--m=12"], 0), ("taylor --mutate=norem", ["taylor", path, "--J=8", "--N=30", f"--K={K}", "--m=12", "--mutate=norem"], 1),
             ("rescheck", ["rescheck", path, f"--dir={w}/s8", f"--K={K}"], 0), ("rescheck --mutate=halve", ["rescheck", path, f"--dir={w}/s8", f"--K={K}", "--mutate=halve"], 1),
             ("plant", ["plant", path, f"--dir={w}/s8", f"--K={K}"], 0), ("plant --mutate=noresolvent", ["plant", path, f"--dir={w}/s8", f"--K={K}", "--mutate=noresolvent"], 1)]
    for tag, extra, muts in (("planted weak coupling (closes)", ["--beta=0.02", "--expect=close"], ("",)), ("planted beta 3 (closes, 2 outside)", ["--beta=3.0", "--expect=close"], ("", "nosuper", "dropcell")), ("planted beta 300 (refused, counts differ)", ["--beta=300.0", "--expect=refuse"], ("",))):
        for mut in muts:
            cases.append((tag + (f" --mutate={mut}" if mut else ""), ["planted", "--L=" + KW.get("L", "24"), "--J=" + KW.get("PJ", "12"), f"--dir={w}/pl_{extra[0][7:]}_{mut or 'plain'}", f"--K={KW.get('PK', '64')}", "--m=24"] + extra + ([f"--mutate={mut}"] if mut else []), 1 if mut else 0))
    ok = True
    for tag, args, want in cases:
        rc, last = run(args); good = rc == want; ok &= good; say(f"  {tag:60s} exit {rc} (want {want})  {'ok' if good else 'FAIL'}   {last[:90]}")
    say(("PASS" if ok else "FAIL") + " controls"); return 0 if ok else 1


def centre_Y_sums(path, sig, JF=130):
    """per power j the sum over mu of |Y_(j,mu)| e^(sig |mu|) of the stored centre, as arb upper bounds (Y exact: hi + lo of the stored double-double; the scaled coefficients of the certificate)"""
    d = json.load(open(path)); out = [arb(0)] * (JF + 1); es = {}
    for r in d["Y"]:
        j, mu = r[0], r[1]
        if j > JF: continue
        z = acb(fmpq(0), fmpq(0)) if False else acb(arb(r[2]) + arb(r[3]), arb(r[4]) + arb(r[5])); e = es.get(abs(mu)) or es.setdefault(abs(mu), (arb(sig) * abs(mu)).exp()); out[j] = out[j] + abs(z) * e
    return [arb(x.upper()) for x in out]


def majorant_values(Yj, rho, x):
    """the generating functions at x of the nonnegative majorants of Y, c, W, Z, G (mode_tail.series_maj): Y(x) = sum Y_j x^j, c(x) = exp(rho/4 int_0^x Y(t)^2 dt), W = c Y, Z = (W - W_0) / (rho x), G = c Z.  Every coefficient of the majorant sequence at power j is at most value x^-j"""
    n = len(Yj); P = [arb(0)] * (2 * n - 1)
    for a in range(n):
        for b in range(n): P[a + b] += Yj[a] * Yj[b]
    xx = arb(x); I = arb(0); xp = xx
    for k in range(2 * n - 1): I += P[k] * xp / (k + 1); xp = xp * xx
    Y = sum((Yj[j] * xx ** j for j in range(n)), arb(0)); c = (rho / 4 * I).exp(); W = c * Y; Z = (W - Yj[0]) / (rho * xx); G = c * Z
    return dict(Y=Y, c=c, W=W, Z=Z, G=G)


def cmd_envelope(path):
    """H3 for the centre, proved (proof/A_all_modes_cut.md section 12): the centre's Y is a polynomial in u (powers <= 130), so the majorant series of Y, c, W, Z, G are entire and their coefficients obey Cauchy's estimate m_j <= M(x) x^-j for every
    x > 0, with M(x) the majorant's value at x (closed forms, in balls).  The float64 pipeline assumes beyond the stored powers (j > JF - 2) the sums a[lim] Q^(j - lim) times --tailmult; this command checks, for every sequence, every
    sigma of --sigmas (and 0) and every power j in (lim, JE], that the assumed value is at or above min over a grid of x of M(x) x^-j; prints the largest ratio bound / assumed (exit 0 when it is at most 1) and the sum beyond JE.
    --mutate=cauchy5 multiplies the bound by 1e5 (the check must fail)"""
    sys.argv = ["mode_cut.py"] + [f"--{k}={v}" for k, v in KW.items() if k in ("q", "kappa", "JM", "nth", "NUc", "JE", "sigmas", "tailmult", "abs")]; sys.path.insert(0, HERE); import mode_cut as mc
    ms, mt = mc.import_modules(); rho, om, F, MF, JF = mt.load(path); n = mt.JE + 1; lim = JF - 2; mult = float(KW.get("tailmult", 1)); ctx.prec = 200; rb = arb(fmpq(1, 36)); sigmas = [0.0] + list(mt.SIGMAS)
    assert abs(float(rho) - 1 / 36) < 1e-15; xs = [1.02 + 0.02 * i for i in range(30)]; worst = 0.0; where = None; rows = []; tail_sum = 0.0; t0 = time.time()
    orig = mt.sequences
    for sg in sigmas:
        Yj = centre_Y_sums(path, sg, JF); vals = {x: majorant_values(Yj, rb, x) for x in xs}; tot, Ym, out = orig(F, MF, JF, rho, sg, n)[0:3]
        for k in "YcWZG":
            E = out[k] * (mult if k else 1)                              # sequences() has the tail at a[lim] Q^i; the --tailmult factor is applied here, not by the patch
            for j in range(lim + 1, n):
                best = min(float((vals[x][k] / arb(x) ** j).upper()) for x in xs) * (1e5 if MUT == "cauchy5" else 1.0)
                if k == "Y" and j <= JF: best = min(best, float(Yj[j].upper()))
                r = best / E[j]
                if r > worst: worst = r; where = (sg, k, j, best, float(E[j]))
            tail_sum = max(tail_sum, sum(min(float((vals[x][k] / arb(x) ** j).upper()) for x in xs) for j in (n, n + 100, n + 1000)))
        say(f"  sigma {sg}: done ({time.time() - t0:.0f} s), worst ratio so far {worst:.3e}")
    ok = worst <= 1.0; say(f"H3 envelope: largest (Cauchy bound / assumed value) over sigma, sequence and power in ({lim}, {n - 1}]: {worst:.3e} at sigma {where[0]}, {where[1]}, power {where[2]} (bound {where[3]:.3e}, assumed {where[4]:.3e}); values at powers {n}, {n + 100}, {n + 1000} at most {tail_sum:.2e}")
    if "csv" in KW: csv_row(KW["csv"], dict(label=KW.get("label", ""), tailmult=mult, q=mt.Q, worst_ratio=worst, sigma=where[0], seq=where[1], power=where[2], bound=where[3], assumed=where[4], beyond_JE=tail_sum))
    say(("PASS" if ok else "FAIL") + " envelope" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_slackcheck(path):
    """F1's control: the data-slack matrix of mode_cut.slack_matrices (entries_delta, nonnegative terms) against the exact change of the entry majorants in balls, entry by entry: the matrix must be at or above the exact one
    (1e-9 relative).  The float64 difference max(e1 - e0, 0) of the first version is computed too and is below the exact matrix in many entries (the slack 1.4e-20 is lost where the stored sum is above 1e-4).
    --mutate=oldslack takes the first version as the matrix: the check must fail.  Heads: --JM layers (default 40: the balls take O(JM^3) operations)"""
    sys.argv = ["mode_cut.py"] + [f"--{k}={v}" for k, v in KW.items() if k in ("q", "kappa", "JM", "nth", "NUc", "JE", "sigmas", "abs", "tailmult", "h2")]; sys.path.insert(0, HERE); import mode_cut as mc; import review_mode_ball as rbl
    ms, mt = mc.import_modules(); rho, om, F, MF, JF = mt.load(path); om_lo = om * (1 - 1e-12) - mt.EPS; mc.patch_hypotheses(mt, np.abs(F["Y"]).sum(1), om_lo); n = mt.JE + 1; nb = mt.JM + 1; ctx.prec = 200; t0 = time.time()
    tot, Ym, sto = mt.sequences(F, MF, JF, rho, 0.0, n)[0:3]; dl = mt.slack_series(sto["Y"], dict(c=sto["c"], Z=sto["Z"]), rho); r_ = arb(fmpq(1, 36))
    S0 = {k: [arb(float(v)) for v in sto[k][:nb + 2]] for k in "YcWG"}; S1 = {k: [arb(float(sto[k][i])) + arb(float(dl[k][i])) for i in range(nb + 2)] for k in "YcWG"}
    b0 = rbl.entries_exact(S0, r_, mt.JM); b1 = rbl.entries_exact(S1, r_, mt.JM); ex = mt.block_matrix(*[np.array([[float((x - y).upper()) * mt.INF for x, y in zip(a, b)] for a, b in zip(p_, q_)]) for p_, q_ in zip(b1, b0)], nb)
    new = mc.slack_matrices(mt, sto, rho, nb, ""); old = mc.slack_matrices(mt, sto, rho, nb, "oldslack"); used = old if MUT == "oldslack" else new; bad = lambda M: int((M < ex * (1 - 1e-9) - 1e-50).sum()); npos = int((ex > 0).sum())
    say(f"JM {mt.JM}: exact slack matrix 2-norm {np.linalg.norm(ex, 2):.3e}; entries_delta {np.linalg.norm(new, 2):.3e} (entries below exact: {bad(new)}); float64 difference of the first version {np.linalg.norm(old, 2):.3e} (entries below exact: {bad(old)} of {npos} positive)  ({time.time() - t0:.0f} s)")
    ok = bad(used) == 0 and np.linalg.norm(ex, 2) > 1e-30; say(("PASS" if ok else "FAIL") + " slackcheck" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_provcontrols(path):
    """F3's control: `run --verify=1` (the check of the cache and the step directory against the centre, nothing else) on the centre, on the centre with omega changed by 1e-6 relative (a second file in --work), with that centre and
    --mutate=nocheck, and on a cache without the centre id (--oldcache).  --cache is a cache of `profile` for this centre (any J: only its id is read).  Expected exits 0, 1, 0, 1.  Exit 0 when all four behave"""
    import subprocess; from decimal import Decimal, getcontext; getcontext().prec = 60; w = KW["work"]; os.makedirs(w, exist_ok=True); me = os.path.abspath(__file__); d = json.load(open(path)); p2 = os.path.join(w, "centre_omega_1e-6.json")
    d["omega"] = str(Decimal(d["omega"]) * (1 + Decimal("1e-6"))); json.dump(d, open(p2, "w"))
    def run(centre, cache, extra=()):
        r = subprocess.run([sys.executable, me, "run", centre, "--J=8", "--N=20", "--K=64", "--m=30", f"--cache={cache}", f"--dir={w}/steps", "--verify=1"] + list(extra), capture_output=True, text=True); out = (r.stdout.strip().splitlines() or [""])[-1]; return r.returncode, out
    cases = [("plain: cache and centre agree", path, KW["cache"], (), 0), ("omega * (1 + 1e-6)", p2, KW["cache"], (), 1), ("omega * (1 + 1e-6), --mutate=nocheck", p2, KW["cache"], ("--mutate=nocheck",), 0), ("cache without a centre id", path, KW["oldcache"], (), 1)]; ok = True
    for tag, c, ca, ex, want in cases:
        rc, out = run(c, ca, ex); good = rc == want; ok &= good; say(f"  {tag:45s} exit {rc} (want {want})  {'ok' if good else 'FAIL'}   {out[:110]}")
    say(("PASS" if ok else "FAIL") + " provcontrols"); return 0 if ok else 1


def _conv(a, b, n):
    out = [arb(0)] * n
    for i, x in enumerate(a):
        if x == 0: continue
        for j in range(min(len(b), n - i)): out[i + j] += x * b[j]
    return out


def cmd_majcheck(path):
    """the float64 majorants this note adds to mode_tail's, against the same real expressions in balls (python-flint, 100 bits) from the same float64 inputs: (1) mode_cut.extend_tail, the recursion that bounds the centre's c, W, Z, G beyond the stored
    window (sigma 0 and --sigma, default 0.6); (2) mode_cut.patch_hypotheses' slack_series (--h2=plain: the certificate's R at every power below the envelope --h2env, the factor of B_omega in dZ): Dc, DW, DZ, DG.  The float64
    value must be at or above the ball's upper end at every power (the pipeline's factors 1 + 1e-12 are in the floats, not in the balls).  --mutate=maj_half halves the float values (the check must fail)"""
    sys.argv = ["mode_cut.py"] + [f"--{k}={v}" for k, v in KW.items() if k in ("q", "kappa", "JM", "nth", "NUc", "JE", "sigmas", "abs", "tailmult", "h2", "h3", "h2env")]; sys.path.insert(0, HERE); import mode_cut as mc
    ms, mt = mc.import_modules(); rho, om, F, MF, JF = mt.load(path); om_lo = om * (1 - 1e-12) - mt.EPS; n = int(KW.get("n", mt.JE + 1)); lim = JF - 2; ctx.prec = 100; rb = arb(rho); t0 = time.time(); ok = True; worst = {}
    orig = mt.sequences; mc.patch_hypotheses(mt, np.abs(F["Y"]).sum(1), om_lo); half = 0.5 if MUT == "maj_half" else 1.0
    for sg in (0.0, float(KW.get("sigma", 0.6))):
        _, _, out0 = orig(F, MF, JF, rho, sg, n)[0:3]; ext = mc.extend_tail(out0, rho, lim, JF, n, mt.INF); Y = [arb(float(v)) for v in ext["Y"]]; E = [x / 2 for x in _conv(Y, Y, n)]; c = [arb(float(v)) for v in out0["c"]]
        for j in range(lim + 1, n): c[j] = rb / (2 * j) * sum((E[a] * c[j - 1 - a] for a in range(j)), arb(0))
        W = [arb(float(v)) for v in out0["W"]]; Wc = _conv(c, Y, n); W[lim + 1:] = Wc[lim + 1:]; Z = [arb(float(v)) for v in out0["Z"]]
        for j in range(lim + 1, n - 1): Z[j] = W[j + 1] / rb
        Zlim_b = W[lim + 1] / rb; Z[lim] = arb(float(ext["Z"][lim])); Z[n - 1] = arb(float(ext["Z"][n - 1]))
        Gc = _conv(c, Z, n); G = [arb(float(v)) for v in out0["G"]]; G[lim + 1:] = Gc[lim + 1:]
        for nm, bl in (("c", c), ("W", W), ("Z", Z[:n - 1]), ("G", G)):
            for j in range(lim if nm == "Z" else lim + 1, len(bl)):
                f = float(ext[nm][j]) * half; u = float((Zlim_b if (nm == "Z" and j == lim) else bl[j]).upper()); r = u / f if f > 0 else float("inf")
                if not f >= u: ok = False
                worst[("ext", sg, nm)] = max(worst.get(("ext", sg, nm), 0.0), r)
        say(f"  extend_tail, sigma {sg}: largest ball upper end / float64 value over the powers beyond {lim}: " + ", ".join(f"{nm} {worst[('ext', sg, nm)]:.12f}" for nm in "cWZG") + f"  ({time.time() - t0:.0f} s)")
    _, _, sto = orig(F, MF, JF, rho, 0.0, n)[0:3]; sto = mc.extend_tail(sto, rho, lim, JF, n, mt.INF); dl = mt.slack_series(sto["Y"], dict(c=sto["c"], Z=sto["Z"]), rho); Ys = [arb(float(v)) for v in sto["Y"]]; dY = [arb(float(v)) for v in dl["Y"]]; cs = [arb(float(v)) for v in sto["c"]]; Zs = [arb(float(v)) for v in sto["Z"]]
    Ed = [x + y / 2 for x, y in zip(_conv(Ys, dY, n), _conv(dY, dY, n))]; e = [arb(1)] + [arb(0)] * (n - 1)
    for j in range(1, n): e[j] = rb / (2 * j) * sum((Ed[a] * e[j - 1 - a] for a in range(j)), arb(0))
    e[0] = arb(0); Dc = _conv(cs, e, n); YpD = [x + y for x, y in zip(Ys, dY)]; DW = [x + y for x, y in zip(_conv(Dc, YpD, n), _conv(cs, dY, n))]; Wc = _conv(cs, Ys, n); dom = arb(float(KW.get("abs", 0))); olo = arb(om_lo)
    DZ = [DW[j + 1] / rb + (dom / (rb * olo) * Wc[j + 1] if KW.get("h2", "plain") == "plain" else arb(0)) for j in range(n - 1)] + [arb(0)]; DG = [x + y for x, y in zip(_conv(Dc, [a + b for a, b in zip(Zs, DZ)], n), _conv(cs, DZ, n))]
    for nm, bl in (("c", Dc), ("W", DW), ("Z", DZ), ("G", DG)):
        for j in range(n - 1):
            f = float(dl[nm][j]) * half; u = float(bl[j].upper())
            if not f >= u: ok = False
            worst[("sl", nm)] = max(worst.get(("sl", nm), 0.0), (u / f if f > 0 else (0.0 if u == 0 else float("inf"))))
    say("  slack_series: largest ball upper end / float64 value: " + ", ".join(f"d{nm} {worst[('sl', nm)]:.12f}" for nm in "cWZG") + f"  ({time.time() - t0:.0f} s)")
    say(("PASS" if ok else "FAIL") + " majcheck" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_compare(_=None):
    """the float64 numbers of mode_cut.py (`run` CSV, --float) against the ball bounds (this program's CSV, --ball) at the same (J, N): a1, aD, adat, eps_th, Rnorm and the left side of the ball run must lie at or above the float64 ones (within --tol, default 1e-3 relative: the float64 values are what the note's
    tables quote) and the counts agree.  Exit 1 otherwise"""
    f = list(csv.DictReader(open(KW["float"]))); b = list(csv.DictReader(open(KW["ball"]))); tol = float(KW.get("tol", 1e-3)); ok = True; n = 0
    for rb in b:
        if "label" in KW and rb["label"] != KW["label"]: continue
        for rf in f:
            if rf["J"] == rb["J"] and rf["N"] == rb["N"]:
                n += 1; line = []
                for k_f, k_b in (("a1", "a1"), ("aD", "aD"), ("adat", "adat"), ("eps_th", "eps_th"), ("Rnorm", "Rnorm"), ("lhs", "lhs")):
                    vf, vb = float(rf[k_f]), float(rb[k_b]); good = vb >= vf * (1 - tol) or vb == float("inf"); ok &= good; line.append(f"{k_b} ball {vb:.3e} / float64 {vf:.3e} {'ok' if good else 'BELOW'}")
                good = int(rf["sd"]) == int(rb["sd"]); ok &= good; line.append(f"count {rb['sd']} / {rf['sd']} {'ok' if good else 'DIFFERS'}"); say(f"J={rb['J']} N={rb['N']}: " + "; ".join(line))
    if not n: say("no common (J, N)"); ok = False
    say(("PASS" if ok else "FAIL") + " compare"); return 0 if ok else 1


def main():
    if not ARGS: print(__doc__); return 2
    c = ARGS[0]
    if c == "check": return cmd_check(ARGS[1])
    if c == "prop": return cmd_prop(ARGS[1])
    if c == "run": return cmd_run(ARGS[1])
    if c == "taylor": return cmd_taylor(ARGS[1])
    if c == "rem": return cmd_rem(ARGS[1])
    if c == "resolv": return cmd_resolv(ARGS[1])
    if c == "plant": return cmd_plant(ARGS[1])
    if c == "planted": return cmd_planted()
    if c == "compare": return cmd_compare()
    if c == "envelope": return cmd_envelope(ARGS[1])
    if c == "slackcheck": return cmd_slackcheck(ARGS[1])
    if c == "majcheck": return cmd_majcheck(ARGS[1])
    if c == "provcontrols": return cmd_provcontrols(ARGS[1])
    if c == "controls": return cmd_controls(ARGS[1])
    if c == "profile": return cmd_profile(ARGS[1])
    if c == "rescheck": return cmd_rescheck(ARGS[1])
    print(__doc__); return 2


if __name__ == "__main__": sys.exit(main())
