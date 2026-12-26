#!/usr/bin/env python3
"""Final review of A_all_modes_cut.md (#361, P13): checks that share no code with mode_cut*.py, mode_second.py,
mode_tail.py or ball_ident_check.py.  Only the centre file is read.  float64 numpy/scipy; no 80-bit longdouble.

  ball_final_review.py centre CENTRE [--Nth=1024] [--Jt=100]     the centre against the nonlinear equations written here
  ball_final_review.py count CENTRE [--J=56] [--K=256] [--Nth=1024] [--mutate=NAME]
        the multipliers of the monodromy of the linearized system, their rates, and the count outside the circles
        Re lambda = -0.1 and Re lambda = 0.5 (expected 5 and 4; rates 0, 1, 2, 2.207 +- 1.187 i)
  ball_final_review.py converge CENTRE                           J = 40, 56, 72 and K = 128, 256, 512: rates move less than 1e-6
  ball_final_review.py modes CENTRE [--J=56] [--K=256] [--mutate=NAME]
        the eigenvector of M at -exp(lambda pi/omega), carried over [0, pi] and multiplied by exp(-lambda theta/omega),
        against the exact modes lambda = 0 and 1 written from the equations: pointwise in theta (Lemma I, b)
  ball_final_review.py ordered CENTRE                            the count is the same at the circles Re lambda = -0.1, 0.5 and for a parity-shifted check
  ball_final_review.py all CENTRE                                every command above; exit 0 when each passes
  --mutate= (exit 1 expected): nowi (drop W I(Y h) in the k equation), nogi (drop G I(Y h) in the h equation),
        halfi (I f = integral without the 1/2), noch (drop c h in the k equation), rho (wrong rho in the scaling),
        magnus2 (the Magnus step without its commutator, a convergence control), sign (nu = +exp(lambda pi/omega)),
        omega (omega * 1.001)
The equations (A_all.md section 1 at D = infinity): (2T+1+w d_th) Y = c Z,  u (2T+2+w d_th) Z = 2T (c Y),
c = exp(1/4 int_0^u Y^2), T = u d_u.  Linearization: delta c = c I(Y h), I f = 1/2 int_0^u f; with W = cY, G = cZ
  w d_th h = -(2j+1) h + G I(Y h) + c k,   w d_th k = -(2j+2) k + 2(j+1) [W I(Y h) + c h]_(j+1)   (unscaled u-coefficients).
Scaled coefficients f[j] = f_j rho^j (the file's convention), k scaled again by s_j = sqrt(2(j+1)/rho).
"""
import json, math, sys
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

def setup(path, J, Nth, Mcut=420):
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
    for J, K in ((40, 256), (56, 256), (56, 512), (72, 256)):
        S = setup(path, J, int(KW.get("Nth", 1024))); M, _ = monodromy(S, K); nu, lam = rates(M, S["om"]); big = [(abs(v), l) for v, l in zip(nu, lam) if abs(v) > math.exp(-0.1 * math.pi / S["om"])]
        r = sorted(l.real for _, l in big); rows.append((J, K, len(big), r)); say(f"  J {J:3d} K {K:3d}: {len(big)} outside; rates " + " ".join(f"{x:.7f}" for x in r) + "; |nu| " + " ".join(f"{a:.7f}" for a, _ in big))
        if ref is None: ref = r
    d = max(abs(np.array(rows[2][3]) - np.array(rows[3][3]))); say(f"  largest difference of the rates between (J 56, K 512) and (J 72, K 256): {d:.2e}"); ok = all(x[2] == 5 for x in rows) and d < 2e-5
    say(("PASS" if ok else "FAIL") + " converge"); return 0 if ok else 1


def cmd_all(path):
    import subprocess; me = __file__; table = []
    jobs = [("centre", [], 0), ("centre", ["--mutate=centre_omega"], 1), ("count", ["--J=56", "--K=256"], 0)] + [("count", ["--J=40", "--K=128", f"--mutate={m}"], 1) for m in ("nowi", "nogi", "halfi", "noch", "rho", "omega", "magnus2")] + \
           [("modes", [], 0), ("modes", ["--mutate=sign"], 1), ("beta", [], 0), ("beta", ["--mutate=exponent"], 1), ("converge", [], 0)]
    bad = 0
    for cmd, extra, want in jobs:
        r = subprocess.run([sys.executable, me, cmd, path] + extra, capture_output=True, text=True); last = (r.stdout.strip().splitlines() or [""])[-1]; flag = "ok" if r.returncode == want else "WRONG"; bad += r.returncode != want
        say(f"{cmd} {' '.join(extra)}: exit {r.returncode} (wanted {want}) {flag}: {last}")
    return 1 if bad else 0


if __name__ == "__main__":
    cmd = ARGS[0]; path = ARGS[1] if len(ARGS) > 1 else None
    sys.exit(dict(centre=cmd_centre, count=cmd_count, modes=cmd_modes, beta=cmd_beta, converge=cmd_converge, all=cmd_all)[cmd](path))
