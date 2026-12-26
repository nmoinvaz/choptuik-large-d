#!/usr/bin/env python3
"""Final review of A_all_modes_cut.md (#361, P13): checks that share no code with mode_cut*.py, mode_second.py,
mode_tail.py or ball_ident_check.py (only `plant` imports mode_cut_ball.py's BallResolvent, to test it).  Only the centre
file is read.  float64 numpy/scipy; no 80-bit longdouble.  Run from solver/inner_conv, OMP_NUM_THREADS=1.

  ball_final_review.py centre CENTRE [--Nth=1024] [--Jt=100]     the centre against the nonlinear equations written here
  ball_final_review.py count CENTRE [--J=56] [--K=256] [--Nth=1024] [--Mc=420] [--mutate=NAME]
        the multipliers of the monodromy of the linearized system, their rates, and the count outside the circles
        Re lambda = -0.1 and Re lambda = 0.5 (expected 5 and 4; rates 0, 1, 2, 2.207 +- 1.187 i)
  ball_final_review.py converge CENTRE                           J = 40, 56, 72, 110 and K = 256, 512: count 5, rates move less than 2e-5
  ball_final_review.py modes CENTRE [--J=56] [--K=256] [--mutate=sign]
        the eigenvector of M at -exp(lambda pi/omega), carried over [0, pi] and multiplied by exp(-lambda theta/omega),
        against the exact modes lambda = 0, 1, 2 written from the equations: pointwise in theta (Lemma I (b), the signs)
  ball_final_review.py blocks CENTRE [--J=80 --J2=110] [--mutate=big]   norms of the blocks of M of a J2 system cut at head J: tail effect on the head
  ball_final_review.py plant CENTRE [--circle=0.5] [--mutate=noresolvent]   the program's BallResolvent on my monodromy, a multiplier planted across the circle
  ball_final_review.py h2x CENTRE [--mutate=nogain]             theta_hh of Lemma H2x (x = 1.25, J = 110) from my own sums of the fields: 0.8822 and 0.4981
  ball_final_review.py beta                                      the closed form of the Dyson constants against the recursion, Wendel's bound (mpmath)
  ball_final_review.py table CENTRE --csv=PATH                   the leading multipliers for several heads (data/ball_final_review.csv)
  ball_final_review.py all CENTRE                                every command above with its mutations; exit 0 when each exit code is as wanted
Command that writes data/ball_final_review.csv:  python3 ball_final_review.py table CENTRE --csv=data/ball_final_review.csv
(digits beyond 1e-8 depend on the BLAS thread count: a rerun with OMP_NUM_THREADS=2 differs by up to 4e-9)
--mutate= (exit 1 expected): nowi (drop W I(Y h) in the k equation), nogi (drop G I(Y h) in the h equation), halfi (I f = integral
        without the 1/2), noch (drop c h in the k equation), rho (rho * 1.1), omega (omega * 1.001), magnus2 (Magnus step without
        its commutator), sign (nu = +exp(lambda pi/omega)), centre_omega (omega * 1.001 in `centre`), big (blocks x 1e12),
        noresolvent (the program's R replaced by 1/r), exponent (pi^(n/2) in the closed form)
The equations (A_all.md section 1 at D = infinity): (2T+1+w d_th) Y = c Z,  u (2T+2+w d_th) Z = 2T (c Y),
c = exp(1/4 int_0^u Y^2), T = u d_u.  Linearization: delta c = c I(Y h), I f = 1/2 int_0^u f; with W = cY, G = cZ
  w d_th h = -(2j+1) h + G I(Y h) + c k,   w d_th k = -(2j+2) k + 2(j+1) [W I(Y h) + c h]_(j+1)   (unscaled u-coefficients).
Scaled coefficients f[j] = f_j rho^j (the file's convention: rows [j, mu, re_hi, im_hi, re_lo, im_lo]), k scaled again by
s_j = sqrt(2(j+1)/rho).  The fields at an angle are evaluated from Fourier coefficients computed on a grid of Nth angles.
"""
import json, math, os, sys
from fractions import Fraction
import numpy as np
import scipy.linalg as sl

KW = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate", "")


def say(*a): print(*a, flush=True)


def load_centre(path):
    d = json.load(open(path)); rho = float(Fraction(d["rho"])); om = float(d["omega"]) * (1.001 if MUT == "centre_omega" else 1.0)
    rows = d["Y"]; M = max(abs(r[1]) for r in rows); J = max(r[0] for r in rows)
    Y = np.zeros((J + 1, 2 * M + 1), complex)
    for j, mu, rh, ih, rl, il in rows: Y[j, mu + M] = (rh + rl) + 1j * (ih + il)
    return rho, om, Y, M


def to_grid(F, Nth):
    """Fourier coefficients F[j, mu + M] (mu in -M..M) -> real values on the grid theta_m = 2 pi m / Nth"""
    M = (F.shape[1] - 1) // 2; G = np.zeros((F.shape[0], Nth), complex)
    for mu in range(-M, M + 1): G[:, mu % Nth] += F[:, mu + M]
    return np.fft.ifft(G, axis=1) * Nth


def from_grid(V, M):
    """values on the grid -> Fourier coefficients for mu in -M..M"""
    Nth = V.shape[1]; Fq = np.fft.fft(V, axis=1) / Nth; out = np.zeros((V.shape[0], 2 * M + 1), complex)
    for mu in range(-M, M + 1): out[:, mu + M] = Fq[:, mu % Nth]
    return out


def conv_j(f, g, jmax):
    """(f g)[j] = sum_a f[a] g[j-a] for j <= jmax (pointwise in theta); f, g have shape (J, Nth)"""
    out = np.zeros((jmax + 1,) + f.shape[1:], f.dtype)
    for j in range(jmax + 1):
        a = np.arange(0, min(j, f.shape[0] - 1) + 1); a = a[(j - a) < g.shape[0]]
        out[j] = np.einsum("a...,a...->...", f[a], g[j - a])
    return out


def fields(rho, om, Y, M, Nth, Jt):
    """c, W, Z, G (scaled, all Fourier coefficients) from Y with the nonlinear equations written here"""
    Yg = to_grid(Y[:Jt + 2], Nth); jm = Jt + 1
    Y2 = conv_j(Yg, Yg, jm); c = np.zeros((jm + 1, Nth), complex); c[0] = 1.0
    for j in range(1, jm + 1):
        c[j] = rho / (4 * j) * np.einsum("a...,a...->...", Y2[:j], c[j - 1 - np.arange(j)])
    W = conv_j(c, Yg, jm); Mf = Nth // 2 - 1
    Wf = from_grid(W, Mf); mus = np.arange(-Mf, Mf + 1)
    Zf = np.zeros((jm, 2 * Mf + 1), complex)
    for j in range(jm):
        Zf[j] = 2 * (j + 1) / (2 * j + 2 + 1j * mus * om) * Wf[j + 1] / rho
    Z = to_grid(Zf, Nth); G = conv_j(c[:jm], Z, jm - 1)
    return dict(Y=Yg[:jm], c=c[:jm], W=W[:jm], Z=Z, G=G, Mf=Mf, mus=mus)


def cmd_centre(path):
    rho, om, Y, M = load_centre(path); Nth = int(KW.get("Nth", 1024)); Jt = int(KW.get("Jt", 100)); F = fields(rho, om, Y, M, Nth, Jt)
    Gf = from_grid(F["G"], F["Mf"]); Yf = np.zeros((Gf.shape[0], 2 * F["Mf"] + 1), complex)
    for mu in range(-M, M + 1): Yf[:, mu + F["Mf"]] = Y[:Gf.shape[0], mu + M]
    mus = F["mus"]; res = np.zeros(Gf.shape[0])
    for j in range(Gf.shape[0]):
        r = Yf[j] - Gf[j] / (2 * j + 1 + 1j * mus * om); res[j] = np.abs(r).max()
    jj = min(Jt - 5, Gf.shape[0] - 1); bad = res[:jj].max()
    say(f"rho {rho:.6f} omega {om:.12f}: nonlinear residual max |Y - A G| over j < {jj}: {bad:.2e} (largest at j = {res[:jj].argmax()}); real part check {np.abs(F['Y'].imag).max():.1e}")
    ok = bad < 1e-14
    if "mutate" in KW and MUT == "rho": pass
    say(("PASS" if ok else "FAIL") + " centre"); return 0 if ok else 1


# ---- the head matrix at a given theta ----------------------------------------------------------------------------------------------------

def setup(path, J, Nth, Mcut=None):
    Mcut = int(KW.get("Mc", 420)) if Mcut is None else Mcut
    rho, om, Y, M = load_centre(path); F = fields(rho, om, Y, M, Nth, J + 3); Mf = F["Mf"]; Mc = min(Mcut, Mf)
    FF = {k: from_grid(F[k], Mf)[:, Mf - Mc:Mf + Mc + 1] for k in ("Y", "c", "W", "G")}
    return dict(rho=rho, om=om, F=FF, Mc=Mc, J=J)


def eval_fields(S, th):
    """real values of Y, c, W, G (scaled, j = 0..J+1) at the angles th: shape (J+2, Q)"""
    Mc = S["Mc"]; E = np.exp(1j * np.outer(np.arange(-Mc, Mc + 1), th)); out = {}
    for k, V in S["F"].items(): out[k] = (V[:S["J"] + 2] @ E).real
    return out


def head_matrices(S, th, mut=""):
    """A(theta) = (-D + C(theta))/omega on (h_j, k~_j), j = 0..J, for every angle in th: shape (Q, n, n), n = 2(J+1)"""
    J = S["J"]; n1 = J + 1; om = S["om"]; Q = len(th); f = eval_fields(S, th); Y, c, W, G = f["Y"], f["c"], f["W"], f["G"]
    rho = S["rho"] * (1.1 if mut == "rho" else 1.0); half = 1.0 if mut == "halfi" else 0.5
    jj = np.arange(n1); s = np.sqrt(2 * (jj + 1) / rho); J1 = np.add.outer(jj, -jj)
    hh = np.zeros((n1, n1, Q)); kh = np.zeros((n1, n1, Q))
    for a in range(J + 1):
        den = (a + jj[None, :] + 1.0) * np.ones((n1, 1)) / half
        b = J1 - 1 - a; ok = b >= 0
        if ok.any() and mut != "nogi": hh[ok] += rho * G[b[ok]] * Y[a][None, :] / den[ok][:, None]
        b = J1 - a; ok = b >= 0
        if ok.any() and mut != "nowi": kh[ok] += rho * W[b[ok]] * Y[a][None, :] / den[ok][:, None]
    if mut != "noch":
        m = J1 + 1; ok = (m >= 0) & (m <= J + 1); kh[ok] += c[m[ok]]
    kh *= (2.0 * (jj + 1) / rho)[:, None, None]
    hk = np.zeros((n1, n1, Q)); ok = J1 >= 0; hk[ok] = c[J1[ok]]
    C = np.zeros((Q, 2 * n1, 2 * n1)); C[:, :n1, :n1] = hh.transpose(2, 0, 1); C[:, :n1, n1:] = (hk * s[None, :, None]).transpose(2, 0, 1); C[:, n1:, :n1] = (kh / s[:, None, None]).transpose(2, 0, 1)
    D = np.concatenate([2 * jj + 1.0, 2 * jj + 2.0])
    return (C - np.diag(D)[None]) / (om * (1.001 if mut == "omega" else 1.0))


def monodromy(S, K, mut=""):
    n = 2 * (S["J"] + 1); h = math.pi / K; M = np.eye(n); g = math.sqrt(3) / 6
    th = np.array([[(k + 0.5 - g) * h, (k + 0.5 + g) * h] for k in range(K)]).ravel(); A = np.concatenate([head_matrices(S, th[i:i + 128], mut) for i in range(0, len(th), 128)])
    steps = []
    for k in range(K):
        A1, A2 = A[2 * k], A[2 * k + 1]; Om = h / 2 * (A1 + A2)
        if mut != "magnus2": Om = Om - math.sqrt(3) / 12 * h * h * (A1 @ A2 - A2 @ A1)
        E = sl.expm(Om); steps.append(E); M = E @ M
    return M, steps


def rates(M, om):
    nu = np.linalg.eigvals(M); lam = (om / math.pi) * np.log(-nu.astype(complex)); i = np.argsort(-np.abs(nu)); return nu[i], lam[i]


def count_outside(nu, om, lam0):
    r = math.exp(lam0 * math.pi / om); return int((np.abs(nu) > r).sum())


EXPECT = [0.0, 1.0, 2.0, 2.207, 2.207]


def cmd_count(path):
    J = int(KW.get("J", 56)); K = int(KW.get("K", 256)); Nth = int(KW.get("Nth", 1024)); S = setup(path, J, Nth); M, _ = monodromy(S, K, MUT); om = S["om"]
    nu, lam = rates(M, om); say(f"J {J}, K {K}, n {M.shape[0]}, omega {om:.10f}, |M| {np.linalg.norm(M, 2):.4e}")
    for v, l in zip(nu[:9], lam[:9]): say(f"  nu {v.real:+.8f}{v.imag:+.8f}i  |nu| {abs(v):.6f}   lambda {l.real:+.6f}{l.imag:+.6f}i")
    n1 = count_outside(nu, om, -0.1); n2 = count_outside(nu, om, 0.5); say(f"outside Re lambda = -0.1 : {n1}   outside Re lambda = 0.5 : {n2}")
    big = lam[np.abs(nu) > math.exp(-0.1 * math.pi / om)]; re = sorted(big.real); pair = [l for l in big if abs(l.imag) > 0.1]
    ok = n1 == 5 and n2 == 4 and len(pair) == 2 and all(abs(abs(l.real) - 2.207) < 2e-3 and abs(abs(l.imag) - 1.187) < 2e-3 for l in pair)
    real = sorted([l.real for l in big if abs(l.imag) < 1e-6]); ok = ok and len(real) == 3 and all(abs(x - y) < float(KW.get("tol", 2e-4)) for x, y in zip(real, [0.0, 1.0, 2.0]))
    say(("PASS" if ok else "FAIL") + " count" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def exact_modes(S, th):
    """(h, k~) of the three exact modes (lambda = 0, 1, 2) at the angles th, written from the equations: shape (3, 2(J+1), Q), k scaled by s_j"""
    J = S["J"]; n1 = J + 1; rho = S["rho"]; om = S["om"]; Mc = S["Mc"]; mus = np.arange(-Mc, Mc + 1); F = S["F"]; jj = np.arange(n1)
    Zf = np.zeros((J + 2, 2 * Mc + 1), complex)
    for j in range(J + 2): Zf[j] = 2 * (j + 1) / (2 * j + 2 + 1j * mus * om) * F["W"][j + 1] / rho
    E = np.exp(1j * np.outer(mus, th)); ev = lambda V, p=0: ((V * ((1j * mus) ** p)[None, :]) @ E).real
    Y, Z, W, G = ev(F["Y"][:J + 2]), ev(Zf), ev(F["W"][:J + 2]), ev(F["G"][:J + 2])
    du = lambda X: (jj + 1)[:, None] * X[1:n1 + 1] / rho                         # d/du of a scaled series, j = 0..J
    Y0 = np.fft.fft(((F["Y"][0] @ np.exp(1j * mus[:, None] * (2 * np.pi * np.arange(256) / 256)[None, :])).real) ** 2) / 256
    zt = np.zeros(2 * Mc + 1, complex)
    for nu in range(-Mc, Mc + 1):
        if nu % 2 == 0: zt[nu + Mc] = Y0[nu % 256] / (1 + 1j * nu * om)
    zeta = (zt @ E).real
    s = np.sqrt(2 * (jj + 1) / rho); out = np.zeros((3, 2 * n1, len(th)))
    h0 = om * ev(F["Y"][:n1], 1); k0 = om * ev(Zf[:n1], 1)
    h1 = G[:n1]; k1 = (2 * (jj + 2) - 2)[:, None] * Z[:n1] + om * ev(Zf[:n1], 1)
    h2 = du(Y) - 0.25 * zeta[None, :] * G[:n1]; k2 = du(Z) - 0.5 * zeta[None, :] * du(W)
    for i, (h, k) in enumerate(((h0, k0), (h1, k1), (h2, k2))): out[i, :n1] = h; out[i, n1:] = k / s[:, None]
    return out


def cmd_modes(path):
    J = int(KW.get("J", 56)); K = int(KW.get("K", 256)); S = setup(path, J, int(KW.get("Nth", 1024))); om = S["om"]; M, steps = monodromy(S, K); h = math.pi / K
    th = np.arange(K + 1) * h; EX = exact_modes(S, th); nu, V = np.linalg.eig(M); worst = []; ok = True; rows = np.r_[0:J - 10, J + 1:2 * J + 1 - 10]
    for i, lam in enumerate((0.0, 1.0, 2.0)):
        target = (1.0 if MUT == "sign" else -1.0) * math.exp(lam * math.pi / om); q = np.argmin(abs(nu - target)); z = V[:, q].real if abs(V[:, q].imag).max() < 1e-8 * abs(V[:, q]).max() else V[:, q]
        y = np.zeros((len(z), K + 1), complex); y[:, 0] = z
        for k in range(K): y[:, k + 1] = steps[k] @ y[:, k]
        v = y * np.exp(-lam * th / om)[None, :]; e = EX[i]; a = (v[rows, 0] @ e[rows, 0]) / (e[rows, 0] @ e[rows, 0])
        err = np.abs(v[rows] - a * e[rows]).max() / np.abs(a * e[rows]).max(); anti = np.abs(v[rows, -1] + v[rows, 0]).max() / np.abs(v[rows, 0]).max(); worst.append((lam, nu[q], err, anti))
        say(f"  lambda {lam:.0f}: eigenvalue of M {nu[q].real:+.7f} (wanted {target:+.7f}); v = exp(-lambda theta/omega) y against the exact mode over theta in [0, pi], rows j < J - 10: max relative difference {err:.2e}; antiperiodic: |v(pi) + v(0)| {anti:.2e}")
        ok = ok and err < 1e-4 and anti < 1e-4 and abs(nu[q] - target) < 1e-4 * abs(target)
    say(("PASS" if ok else "FAIL") + " modes" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_beta(path=None):
    """the closed form of the Dyson constants: prod_{i<n} B(1/2, (i+1)/2) = pi^((n+1)/2)/Gamma((n+1)/2), against the recursion; Wendel's bound; own code, mpmath"""
    import mpmath as mp
    mp.mp.dps = 60; ok = True; K = mp.mpf(1)
    for n in range(0, 120):
        closed = mp.pi ** (mp.mpf(n) / 2 if MUT == "exponent" else mp.mpf(n + 1) / 2) / mp.gamma(mp.mpf(n + 1) / 2)
        if abs(K - closed) > mp.mpf(10) ** -40 * closed: ok = False; say(f"  n {n}: recursion {mp.nstr(K, 12)} closed form {mp.nstr(closed, 12)}"); break
        B = mp.beta(mp.mpf(1) / 2, mp.mpf(n + 1) / 2); x = mp.mpf(n + 1) / 2; w = mp.sqrt(mp.pi / x) * mp.sqrt(1 + 1 / (2 * x))
        if not B <= w: ok = False; say(f"  Wendel fails at n {n}")
        K *= B
    say("  K_n/K_0 kappa^-n: recursion and closed form agree to 1e-40 for n < 120; B(1/2, x) <= sqrt(pi/x) sqrt(1 + 1/(2x)) for x = 1/2 ... 60")
    say(("PASS" if ok else "FAIL") + " beta" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_converge(path):
    rows = []; ok = True; ref = None
    for J, K in ((40, 256), (56, 256), (56, 512), (72, 256), (110, 256)):
        S = setup(path, J, int(KW.get("Nth", 1024))); M, _ = monodromy(S, K); nu, lam = rates(M, S["om"]); big = [(abs(v), l) for v, l in zip(nu, lam) if abs(v) > math.exp(-0.1 * math.pi / S["om"])]
        r = sorted(l.real for _, l in big); rows.append((J, K, len(big), r)); say(f"  J {J:3d} K {K:3d}: {len(big)} outside; rates " + " ".join(f"{x:.7f}" for x in r) + "; |nu| " + " ".join(f"{a:.7f}" for a, _ in big))
        if ref is None: ref = r
    d = max(abs(np.array(rows[2][3]) - np.array(rows[3][3])).max(), abs(np.array(rows[3][3]) - np.array(rows[4][3])).max()); say(f"  largest difference of the rates between (J 56, K 512), (J 72, K 256) and (J 110, K 256): {d:.2e}"); ok = all(x[2] == 5 for x in rows) and d < 2e-5
    say(("PASS" if ok else "FAIL") + " converge"); return 0 if ok else 1


def cmd_plant(path):
    """the program's BallResolvent (mode_cut_ball.py, imported with --circle) on MY float64 monodromy of the head (J = 56): the smallest rank-one change E0 that puts an eigenvalue of M on the circle; at 0.5, 1, 1.5, -1.5 times
    E0 the count outside (my own eigvals) is compared with the program's bound b of sup_z |R E| (sum of squares of the column bounds of R E0).  Wanted: b >= the true sup|R E| on 96 values of z, and b >= 1 wherever the count moved.
    --circle=0.5 (default) or -0.1; --mutate=noresolvent (R replaced by 1/r in the program) must exit 1"""
    J = int(KW.get("J", 56)); K = int(KW.get("K", 256)); circ = KW.get("circle", "0.5"); S = setup(path, J, 1024); M, _ = monodromy(S, K)
    sys.argv = ["mode_cut_ball.py", f"--circle={circ}"] + ([f"--mutate={MUT}"] if MUT else []); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import mode_cut_ball as mb
    mb.ctx.prec = 128; om, r = mb.omega_r(path); rf = float(r.mid()); R = mb.BallResolvent(mb.from_np(M), r, verbose=False); n = M.shape[0]; I = np.eye(n); Mc = M.astype(complex)
    f = lambda t: np.linalg.svd(rf * np.exp(1j * t) * I - Mc, compute_uv=False)[-1]; ts = np.linspace(0, 2 * np.pi, 361); t = ts[int(np.argmin([f(x) for x in ts]))]
    for step in (2e-3, 2e-4, 2e-5, 2e-6):
        g = t + np.linspace(-10, 10, 21) * step; t = g[int(np.argmin([f(x) for x in g]))]
    U, Sg, V = np.linalg.svd(rf * np.exp(1j * t) * I - Mc); E0 = Sg[-1] * np.outer(U[:, -1], V[-1, :]); count = lambda X: int((np.abs(np.linalg.eigvals(X)) > rf).sum())
    base = count(Mc); say(f"circle Re lambda = {circ}: r = {rf:.6f}; the program's Schur form: sd {R.sd}, K0 {R.K0}, |R| {R.Rnorm:.3e}; my count {base}; smallest change reaching the circle {Sg[-1]:.3e}")
    ok = R.sd == base; zs = rf * np.exp(2j * np.pi * (np.arange(96) + 0.5) / 96); cb = R.apply(mb.from_np(E0))
    for fac in (0.5, 1.0, 1.5, -1.5):
        b = abs(fac) * float(np.sqrt((cb ** 2).sum())); c = count(Mc + fac * E0); moved = c != base; tr = max(np.linalg.norm(np.linalg.solve(z * I - Mc, fac * E0), 2) for z in zs)
        good = b >= tr * 0.999 and (b >= 1.0 or not moved) and (abs(fac) < 1.0 or b >= 1.0); ok &= good
        say(f"  planted {fac:+.1f} x the change: count outside {c} (unplanted {base}), true sup|R E| >= {tr:.2e}, program's bound {b:.2e}: {'refused' if b >= 1 else 'accepted'}  {'ok' if good else 'FAIL'}")
    say(("PASS" if ok else "FAIL") + " plant" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_table(path):
    """CSV of the leading multipliers for several heads: columns J, K, Mc (harmonics kept in the fields), rank, |nu|, Re nu, Im nu, Re lambda, Im lambda; and the counts outside the two circles.  --csv=PATH"""
    out = [("J", "K", "Mc", "rank", "abs_nu", "re_nu", "im_nu", "re_lambda", "im_lambda", "outside_m0.1", "outside_0.5")]
    for J, K, Mc in ((40, 256, 420), (56, 256, 420), (56, 512, 420), (56, 256, 31), (56, 256, 61), (56, 256, 101), (56, 256, 215), (80, 256, 420), (110, 256, 420)):
        KW["Mc"] = str(Mc); S = setup(path, J, 1024); M, _ = monodromy(S, K); nu, lam = rates(M, S["om"]); a = count_outside(nu, S["om"], -0.1); b = count_outside(nu, S["om"], 0.5)
        for i in range(8): out.append((J, K, Mc, i, f"{abs(nu[i]):.9f}", f"{nu[i].real:.9f}", f"{nu[i].imag:.9f}", f"{lam[i].real:.9f}", f"{lam[i].imag:.9f}", a, b))
        say(f"  J {J} K {K} Mc {Mc}: outside {a} / {b}; rates " + " ".join(f"{l.real:.6f}" for l in lam[:6]))
    if "csv" in KW:
        import csv
        with open(KW["csv"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows(out)
    say("PASS table"); return 0


def cmd_blocks(path):
    """the blocks of M for a whole system truncated at J2 = 110 (head J = 80): float64 norms of M_th, M_tt, M_ht against the note's bounds eps_th = eps_tt = 9.294e-4 (Lemma 2, J = 80), and |M_hh - M~_80| against the float64 floor.
    The tail here is the part j = 81 ... 110 of the same system, so this is a lower bound of the true tail's effect, a sanity check of the sizes and not a bound.  --mutate=big (blocks x 1e12) must exit 1"""
    J1 = int(KW.get("J", 80)); J2 = int(KW.get("J2", 110)); K = int(KW.get("K", 256)); S2 = setup(path, J2, 1024); M2, _ = monodromy(S2, K); S1 = setup(path, J1, 1024); M1, _ = monodromy(S1, K)
    n2 = J2 + 1; n1 = J1 + 1; hi = np.r_[0:n1, n2:n2 + n1]; ti = np.setdiff1d(np.arange(2 * n2), hi); mult = 1e12 if MUT == "big" else 1.0
    Mth = M2[np.ix_(ti, hi)] * mult; Mtt = M2[np.ix_(ti, ti)] * mult; Mht = M2[np.ix_(hi, ti)] * mult; Ehh = (M2[np.ix_(hi, hi)] - M1) * mult
    nz = lambda X: np.linalg.norm(X, 2); say(f"J {J1} head inside J {J2}, K {K}: |M_th| {nz(Mth):.3e}, |M_tt| {nz(Mtt):.3e}, |M_ht| {nz(Mht):.3e}, |M_hh - M~| {nz(Ehh):.3e}, |M_hh| {nz(M1):.3e}")
    A = head_matrices(S2, np.array([0.3, 1.7]), "")[:, :, :]; nzp = [(int(i), int(j)) for i, j in zip(*np.nonzero(np.abs(A[0][np.ix_(hi, ti)]) > 0))]
    one = [(hi[i], ti[j]) for i, j in nzp]; say(f"entries of A(theta) from the tail (layers > {J1}) into the head: {len(one)} nonzero, at (row, column) {[(int(a), int(b)) for a, b in one]} (k_J = {n2 + J1}, h_(J+1) = {J1 + 1})")
    eps = 9.294e-4; ok = nz(Mth) < eps and nz(Mtt) < eps and nz(Mht) < eps * 1e3 and one == [(n2 + J1, J1 + 1)] and bool(np.allclose(np.abs(A[0][np.ix_(hi, ti)]).sum(), np.abs(A[0][n2 + J1, J1 + 1])))
    say(("PASS" if ok else "FAIL") + " blocks" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_h2x(path):
    """a spot check of Lemma H2x's central constant theta_hh (section 10.4, x = 1.25, J = 110) from sums of my own fields: plain per-power l1 sums s_j(f) = sum_mu |f[j, mu]| of Y, c, Z (all powers up to --Jt=330, the tail
    beyond is bounded by the last ratio), the weighted norms ||f||_x = sum_j x^j s_j, then the formulas of 10.4 (a), (b).  Wanted: theta_hh = 0.8822 (the note; the second review's balls 0.88212) and theta_hh(1) = 0.4981 to 3 digits.
    --mutate=nogain multiplies theta_hh by 2J + 1 (the factor of A dropped): exit 1"""
    x = float(KW.get("x", 1.25)); J = int(KW.get("J", 110)); Jt = int(KW.get("Jt", 330)); rt = 1.37e-20; rho, om, Y, M = load_centre(path); F = fields(rho, om, Y, M, 2048, Jt)
    sY = np.abs(F["Y"]).sum(1) if False else None
    Yg = to_grid(Y[:131], 2048); sY = np.abs(from_grid(Yg, 400)).sum(1); sc = np.abs(from_grid(F["c"], 400)).sum(1); Zf = np.zeros((F["Z"].shape[0], 2 * 400 + 1), complex); Zc = from_grid(F["Z"], 400); sZ = np.abs(Zc).sum(1)
    def wn(s, xx): j = np.arange(len(s)); t = s * xx ** j; return float(t.sum()), float(t[-1] / t.sum())
    out = {}
    for xx in (x, 1.0):
        nY, rY = wn(sY, xx); nc, rc = wn(sc, xx); nZ, rZ = wn(sZ, xx); j = np.arange(len(sY)); Ymaj = lambda t: (sY * t ** j).sum()
        tt = np.linspace(0, xx, 4001); integ = float(np.trapezoid(np.array([Ymaj(t) ** 2 for t in tt]), tt)); Cmaj = math.exp(0.25 * rho * integ * 1.001)
        sb = 2.172e-6 if xx > 1 else 2.172e-6; sl = xx ** (J - 1) * rt; epsc = Cmaj ** 2 * (rho * xx / 4) * 2 * (nY + sb + sl) * (sb + sl)
        NY = nY + sb + sl; Nc = nc + epsc; NZ = nZ + (epsc * NY + nc * (sb + sl)) / (rho * xx); qL = rho * xx * NY ** 2 / (4 * (J + 2))
        kh = (1 - qL) ** -1 * (rho * xx / (4 * (J + 1))) * 2 * NY * Nc; th = (kh * NZ + Nc * (kh * NY + Nc) / (rho * xx)) / (2 * J + 1) * (2 * J + 1 if MUT == "nogain" else 1.0); out[xx] = th
        say(f"  x {xx}: |Y|_x {nY:.4f}, |c|_x {nc:.4f}, |Z|_x {nZ:.4f} (last-term share {max(rY, rc, rZ):.1e}); C_maj {Cmaj:.4f}; N_Y {NY:.4f} N_c {Nc:.4f} N_Z {NZ:.4f}; q_L {qL:.4f}; kappa_h {kh:.4f}; theta_hh {th:.4f}")
    ok = abs(out[x] - 0.8822) < 3e-3 and abs(out[1.0] - 0.4981) < 3e-3 and out[x] < 1
    say(f"  note: theta_hh(x = {x}, J = {J}) = 0.8822, theta_hh(1) = 0.4981; mine {out[x]:.4f}, {out[1.0]:.4f}"); say(("PASS" if ok else "FAIL") + " h2x" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_all(path):
    import subprocess; me = __file__; table = []
    jobs = [("centre", [], 0), ("centre", ["--mutate=centre_omega"], 1), ("count", ["--J=56", "--K=256"], 0)] + [("count", ["--J=40", "--K=128", f"--mutate={m}"], 1) for m in ("nowi", "nogi", "halfi", "noch", "rho", "omega", "magnus2")] + \
           [("plant", ["--circle=0.5"], 0), ("plant", ["--circle=0.5", "--mutate=noresolvent"], 1), ("plant", ["--circle=-0.1"], 0), ("h2x", [], 0), ("h2x", ["--mutate=nogain"], 1), ("blocks", [], 0), ("blocks", ["--mutate=big"], 1), ("modes", [], 0), ("modes", ["--mutate=sign"], 1), ("beta", [], 0), ("beta", ["--mutate=exponent"], 1), ("converge", [], 0)]
    bad = 0
    for cmd, extra, want in jobs:
        r = subprocess.run([sys.executable, me, cmd, path] + extra, capture_output=True, text=True); last = (r.stdout.strip().splitlines() or [""])[-1]; flag = "ok" if r.returncode == want else "WRONG"; bad += r.returncode != want
        say(f"{cmd} {' '.join(extra)}: exit {r.returncode} (wanted {want}) {flag}: {last}")
    return 1 if bad else 0


if __name__ == "__main__":
    cmd = ARGS[0]; path = ARGS[1] if len(ARGS) > 1 else None
    sys.exit(dict(centre=cmd_centre, count=cmd_count, modes=cmd_modes, plant=cmd_plant, h2x=cmd_h2x, blocks=cmd_blocks, table=cmd_table, beta=cmd_beta, converge=cmd_converge, all=cmd_all)[cmd](path))
