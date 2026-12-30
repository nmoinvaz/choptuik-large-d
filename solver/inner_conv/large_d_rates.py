#!/usr/bin/env python3
"""large_d_rates.py: a growth rate of an echoing solution as a power series in e = 1/(D - 2), every coefficient from the equations at D = infinity (#1326).

The background X = sum_j X_j e^j is the one of large_d_series.py, and each of its orders is used as soon as it is closed.  A mode e^(lam tau) has y, z (odd harmonics, all signs)
and the changes eps of E and gam of c, which are not unknowns:
    P = Y y + e u Z z,   eps_j = P_j + T_0 + ... + T_(j-1),   T = (u E) P + u eps (Q/2 - 2E) - 2 (1 + delta) eps,   gam = c S(eps)      (S: the integral that gives ln c from E)
    (1 + 2 delta + w d_theta + lam) y = c dW + gam W,   (2 + 2 delta + w d_theta + lam) z = c dB + gam B,
    dW = z + e [(1 + 2 delta) z + (u E) z + u eps Z],   dB = 2 (1 - v)^2 y_v / a + eps Y + E y.
With lam = sum lam_j e^j and (y, z) = sum u_j e^j, order j reads (A_0 + lam_0) u_j + lam_j u_0 = -(terms of the orders below), one operator for every order, bordered by u_j[idx] = 0.
float64 factors the bordered operator; each order is refined with residuals in `--prec` bits (the residual with u_j = 0 once, then only the orders-0 terms that carry u_j).
The modes lam = 0 (theta shift) and lam = 1 (time shift) have lam_j = 0 for every j >= 1.

    large_d_rates.py run STATE OUT.json --targets=re,im[;re,im...] [--J= --M= --a= --K= --prec= --names=]   lam_j of each rate whose order-0 value is near a target
    large_d_rates.py check STATE [--mutate=dropx|nometric]    the rates 0 and 1 and the front: lam_j = 0, j >= 1, and a1 of the front against solver/newmath/dot_slope.csv; exit 1 on a failure
STATE is nK.txt at D = infinity (a ladder text state).  --M must be odd.  --mutate=dropx zeroes one order of X (--dropj, 2); nometric drops eps and gam."""
import json, os, sys, time
import numpy as np
import scipy.linalg as sl
from flint import arb, acb, acb_series, ctx, fmpq

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import large_d_series as lds  # noqa: E402
KW = lds.KW; ARGS = lds.ARGS; MUT = KW.get("mutate", "")


def say(t): print(t, flush=True)


def cfl(f, N):
    c = f.coeffs(); return c + [acb(0)] * (N - len(c))


class Modes:
    """one rate: its orders on the half-period grid of the background s (a large_d_series.Solve)"""
    def __init__(m, s, lam_guess):
        q = m.q = s.q; m.s = s; m.N, m.G, m.M = q.N, q.G, q.M; m.nm = q.M + 1; m.mu = [int(x) for x in np.arange(-q.M, q.M + 1, 2)]; m.a = q.a; N = q.N
        cs = [(arb(fmpq(i, q.G)).cos_pi(), arb(fmpq(i, q.G)).sin_pi()) for i in range(2 * q.G)]
        m.ex = [[acb(*cs[u * g % (2 * q.G)]) for g in range(q.G)] for u in m.mu]; m.exc = [[acb(*cs[u * g % (2 * q.G)]).conjugate() / q.G for g in range(q.G)] for u in m.mu]
        m.zero = acb_series([0], N); m.rr = acb_series([acb(k + 1) for k in range(N)], N); m.lguess = lam_guess
        m.y, m.z, m.yt, m.zt, m.P, m.eps, m.sig, m.gam, m.dW, m.dB, m.Tsum, m.Hy, m.Hz, m.lam = ([] for _ in range(14))
        m.Y, m.Z, m.E, m.uE, m.c, m.W, m.B, m.Gl, m.w = ([] for _ in range(9))

    def take(m, j, drop=False):
        """the background of order j (zero when it is the one dropped by --mutate=dropx)"""
        s, G = m.s, range(m.G); z = lambda x: x * 0 if drop else x
        for L, S in ((m.Y, s.Y), (m.Z, s.Z), (m.E, s.E), (m.uE, s.uE), (m.c, s.c), (m.W, s.W), (m.B, s.B)): m.store(L, j, [z(x) for x in S[j]])
        m.store(m.Gl, j, [z(s.X[j][g] - s.E[j][g]) for g in G]); m.store(m.w, j, z(s.w[j]))

    def U(m, f): c = cfl(f, m.N); o, t = [acb(0)], acb(0); [o.append(m.a * (t := t + x)) for x in c[:-1]]; return acb_series(o, m.N)
    def dl(m, f): c = cfl(f, m.N); return acb_series([k * c[k] - (k - 1) * c[k - 1] if k else acb(0) for k in range(m.N)], m.N)
    def DY(m, f): c = cfl(f, m.N) + [acb(0)]; return acb_series([2 * ((k + 1) * c[k + 1] - 2 * k * c[k] + ((k - 1) * c[k - 1] if k else 0)) / m.a for k in range(m.N)], m.N)
    def S(m, f): return acb_series(((f * m.rr) * (m.a / 2)).integral().coeffs()[:m.N], m.N)
    def to_grid(m, H): return [sum((H[k] * m.ex[k][g] for k in range(m.nm)), m.zero) for g in range(m.G)]
    def to_harm(m, F): return [sum((F[g] * m.exc[k][g] for g in range(m.G)), m.zero) for k in range(m.nm)]
    def dth(m, H): return [H[k] * acb(0, m.mu[k]) for k in range(m.nm)]
    def store(m, L, j, x): del L[j:]; L.append(x)

    def cv(m, A, B, j, g, shift=0):
        """sum_i A_i B_(j - shift - i) at the grid point g"""
        t = m.zero
        for i in range(j - shift + 1): t += A[i][g] * B[j - shift - i][g]
        return t

    def full(m, j, Hy, Hz, lj):
        """the residual's harmonics of order j from (u_j, lam_j) and the orders below; leaves the fields of order j in m"""
        G = range(m.G); yg, zg = m.to_grid(Hy), m.to_grid(Hz); lj = acb(lj)
        for L, x in ((m.y, yg), (m.z, zg), (m.yt, m.to_grid(m.dth(Hy))), (m.zt, m.to_grid(m.dth(Hz))), (m.Hy, Hy), (m.Hz, Hz), (m.lam, lj)): m.store(L, j, x)
        for L in (m.P, m.eps, m.sig, m.gam, m.dW, m.dB, m.Tsum): del L[j:]
        P = [m.cv(m.Y, m.y, j, g) + (m.U(m.cv(m.Z, m.z, j, g, 1)) if j else 0) for g in G]; m.P.append(P)
        eps = [P[g] + (m.Tsum[j - 1][g] if j else 0) for g in G]
        if MUT == "nometric": eps = [m.zero for g in G]
        m.eps.append(eps); m.sig.append([m.S(x) for x in eps]); m.gam.append([m.cv(m.c, m.sig, j, g) for g in G] if MUT != "nometric" else [m.zero for g in G])
        m.dW.append([zg[g] + ((m.z[j - 1][g] + 2 * m.dl(m.z[j - 1][g]) + m.cv(m.uE, m.z, j, g, 1) + m.U(m.cv(m.Z, m.eps, j, g, 1))) if j else 0) for g in G])
        m.dB.append([m.DY(yg[g]) + m.cv(m.E, m.y, j, g) + m.cv(m.Y, m.eps, j, g) for g in G])
        out = []
        for F, Ft, R, Bg, p in ((m.y, m.yt, m.dW, m.W, 1), (m.z, m.zt, m.dB, m.B, 2)):
            f = []
            for g in G:
                t = F[j][g] * p + 2 * m.dl(F[j][g])
                for i in range(j + 1): t += Ft[j - i][g] * m.w[i] + F[j - i][g] * m.lam[i]
                f.append(t - m.cv(m.c, R, j, g) - m.cv(Bg, m.gam, j, g))
            out.append(m.to_harm(f))
        return out

    def top(m, j, Hy, Hz, lj):
        """the part of the residual of order j that is linear in (u_j, lam_j): (A_0 + lam_0) u_j + lam_j u_0"""
        G = range(m.G); yg, zg = m.to_grid(Hy), m.to_grid(Hz); lj = acb(lj); lam0, w0 = m.lam[0], m.w[0]; ytg, ztg = m.to_grid(m.dth(Hy)), m.to_grid(m.dth(Hz))
        eps = [m.Y[0][g] * yg[g] for g in G] if MUT != "nometric" else [m.zero for g in G]; gam = [m.c[0][g] * m.S(eps[g]) for g in G]; out = []
        for part, (F, Ft, F0) in enumerate(((yg, ytg, m.y[0]), (zg, ztg, m.z[0]))):
            f = []
            for g in G:
                R = zg[g] if part == 0 else m.DY(yg[g]) + m.E[0][g] * yg[g] + m.Y[0][g] * eps[g]
                f.append(F[g] * (part + 1) + 2 * m.dl(F[g]) + Ft[g] * w0 + F[g] * lam0 + F0[g] * lj - m.c[0][g] * R - (m.W[0][g] if part == 0 else m.B[0][g]) * gam[g])
            out.append(m.to_harm(f))
        return out

    def close(m, j):
        G = range(m.G); T = [m.cv(m.uE, m.P, j, g) + m.U(m.cv(m.Gl, m.eps, j, g)) - 2 * (m.eps[j][g] + m.dl(m.eps[j][g])) for g in G]
        m.Tsum.append([T[g] + (m.Tsum[j - 1][g] if j else 0) for g in G])


def vec(R, N):
    cs = [[cfl(r, N) for r in R[p]] for p in (0, 1)]
    return np.array([complex(float(cs[p][a][k].real.mid()), float(cs[p][a][k].imag.mid())) for p in (0, 1) for k in range(N) for a in range(len(cs[p]))])


def unvec(d, N, nm, unit):
    ix = lambda p, k, a: d[(p * N + k) * nm + a]
    return [[acb_series([acb(ix(p, k, a).real * unit, ix(p, k, a).imag * unit) for k in range(N)], N) for a in range(nm)] for p in (0, 1)]


def midc(f, N): return acb_series([acb(x.real.mid(), x.imag.mid()) for x in cfl(f, N)], N)


def operator0(m):
    """A_0 in float64, rows and columns (part, power in v, harmonic mu)"""
    s, q = m.s, m.q; N, G, nm = m.N, m.G, m.nm; fl = lambda f: np.array([float(x) for x in q.cf(f)]); k = np.arange(N); idx = k[:, None] - k[None, :]
    tz = lambda c: np.where(idx >= 0, c[np.abs(idx)], 0.0); a = float(q.a); w0 = float(s.w[0])
    It = np.zeros((N, N)); It[k[1:], k[:-1]] = 1 / k[1:]; r = tz(np.arange(1, N + 1.0))
    dl = np.diag(k * 1.0); dl[k[1:], k[:-1]] -= k[:-1]; DY = np.diag(-4.0 * k / a); DY[k[:-1], k[1:]] += 2 * k[1:] / a; DY[k[1:], k[:-1]] += 2 * k[:-1] / a
    syn = np.array([[complex(float(x.real), float(x.imag)) for x in row] for row in m.ex]); pro = np.array([[complex(float(x.real), float(x.imag)) for x in row] for row in m.exc])
    A = np.zeros((2, N, nm, 2, N, nm), complex)
    for g in range(G):
        Y, Z, E, c, B = (tz(fl(x[0][g])) for x in (s.Y, s.Z, s.E, s.c, s.B)); dc = c @ It @ r @ Y * (a / 2); P = np.einsum("a,b->ab", pro[:, g], syn[:, g])
        mg = {(0, 0): -Z @ dc, (0, 1): -c, (1, 0): -B @ dc - c @ (DY + Y @ Y + E)}
        if MUT == "nometric": mg = {(0, 1): -c, (1, 0): -c @ DY - c @ E}
        for (i, j), mm in mg.items(): A[i, :, :, j, :, :] += np.einsum("kl,ab->kalb", mm, P)
    for part in (0, 1):
        for aa in range(nm): A[part, :, aa, part, :, aa] += (part + 1) * np.eye(N) + 2 * dl + 1j * m.mu[aa] * w0 * np.eye(N)
    return A.reshape(2 * N * nm, 2 * N * nm)


def start_pair(A0, guess):
    """lam_0 and u_0 in float64 near the guess (inverse iteration, then bordered Newton steps), and the factored bordered operator"""
    n = A0.shape[0]; rng = np.random.default_rng(1); u = rng.standard_normal(n) + 1j * rng.standard_normal(n); lu = sl.lu_factor(A0 + complex(guess) * np.eye(n))
    for it in range(6): u = sl.lu_solve(lu, u); u /= np.linalg.norm(u)
    lam = -(u.conj() @ (A0 @ u)); idx = int(np.argmax(np.abs(u))); u = u / u[idx]; B = np.zeros((n + 1, n + 1), complex); B[:n, :n] = A0 + lam * np.eye(n); B[:n, n] = u; B[n, idx] = 1; lu = sl.lu_factor(B)
    for it in range(3):
        r = np.append((A0 + lam * np.eye(n)) @ u, 0); d = sl.lu_solve(lu, r); u = u - d[:n]; lam = lam - d[n]
    return lam, u, idx, lu


def run(path, out=None):
    res = {"names": [], "lam": [], "size": [], "args": dict(KW)}; targets = [tuple(float(x) for x in t.split(",")) for t in KW["targets"].split(";")]; modes = []; t0 = time.time()
    tol = None; orig_close = lds.Solve.close; drop = int(KW.get("dropj", 2))

    def setup(s):
        nonlocal tol
        tol = 10.0 ** (-0.301 * ctx.prec * 0.8)
        for k, tgt in enumerate(targets):
            md = Modes(s, complex(*tgt)); modes.append(md); md.take(0)
        A0 = operator0(modes[0]); n = md.n = A0.shape[0]; say(f"A_0 built, n {n}  [{time.time() - t0:.0f} s]")
        for md in modes:
            md.lam0f, md.u0f, md.idx, md.lu = start_pair(A0, md.lguess); md.n = n
            say(f"rate near {md.lguess}: lam_0 {md.lam0f:.10f}, float64 residual {np.linalg.norm(A0 @ md.u0f + md.lam0f * md.u0f):.1e}  [{time.time() - t0:.0f} s]")
            res["names"].append(str(md.lguess)); res["lam"].append([]); res["size"].append([])

    def order(md, k, j):
        N, nm = md.N, md.nm; lastc = None; top = 0.0; n = md.n; take = lambda d: (d[:n], d[n])
        if j == 0:
            Hy = [acb_series([acb(md.u0f[kk * nm + a]) for kk in range(N)], N) for a in range(nm)]; Hz = [acb_series([acb(md.u0f[(N + kk) * nm + a]) for kk in range(N)], N) for a in range(nm)]; lj = acb(md.lam0f)
            for it in range(60):
                r = vec(md.full(0, Hy, Hz, lj), N); unit = np.abs(r).max() or 1.0; d = sl.lu_solve(md.lu, np.append(r / unit, 0)); step = float(np.abs(d).max()) * unit; U = unvec(d[:n], N, nm, unit)
                Hy = [midc(Hy[a] - U[0][a], N) for a in range(nm)]; Hz = [midc(Hz[a] - U[1][a], N) for a in range(nm)]; lj = acb((lj.real - d[n].real * unit).mid(), (lj.imag - d[n].imag * unit).mid()); top = max(top, step)
                if step < tol * top or step < tol: break
                if lastc is not None and step > 0.5 * lastc and it > 3: break
                lastc = step
        else:
            zero = [acb_series([0], N) for _ in range(nm)]; known = md.full(j, zero, zero, 0); Hy, Hz, lj = zero, zero, acb(0)
            for it in range(80):
                Rt = md.top(j, Hy, Hz, lj); r = vec([[known[p][a] + Rt[p][a] for a in range(nm)] for p in (0, 1)], N); unit = np.abs(r).max() or 1.0; d = sl.lu_solve(md.lu, np.append(r / unit, 0)); step = float(np.abs(d).max()) * unit; U = unvec(d[:n], N, nm, unit)
                Hy = [midc(Hy[a] - U[0][a], N) for a in range(nm)]; Hz = [midc(Hz[a] - U[1][a], N) for a in range(nm)]; lj = acb((lj.real - d[n].real * unit).mid(), (lj.imag - d[n].imag * unit).mid()); top = max(top, step)
                if step < tol * top or step == 0: break
                if lastc is not None and step > 0.5 * lastc and it > 3: break
                lastc = step
        R = md.full(j, Hy, Hz, lj); md.close(j)
        if j == 0 or j < 3: say(f"   full residual {np.abs(vec(R, N)).max():.1e}")
        res["lam"][k].append([lj.real.str(60, radius=False), lj.imag.str(60, radius=False)]); res["size"][k].append(top)
        say(f"rate {k} order {j:3d}: lam_j {complex(lj):+.12e}  passes {it + 1}, last step {step:.1e} of {top:.1e}  [{time.time() - t0:.0f} s]")

    def hook(s, j):
        orig_close(s, j)
        if j == 0: setup(s)
        else:
            for md in modes: md.take(j, MUT == "dropx" and j == drop)
        for k, md in enumerate(modes): order(md, k, j)
        out and json.dump(res, open(out, "w"))

    lds.Solve.close = hook
    try: lds.run(path, None)
    finally: lds.Solve.close = orig_close
    return res


def check(path):
    """the rates 0 and 1 have lam_j = 0 (j >= 1) and the front's first slope is the one of solver/newmath/dot_slope.csv; each is a failure when missed"""
    for k, v in (("M", 17), ("J", 60), ("K", 4), ("prec", 200), ("targets", "2,0;1,0;0,0")): KW.setdefault(k, str(v))
    res = run(path); lam = [[complex(float(re), float(im)) for re, im in r] for r in res["lam"]]; ok = True; K = int(KW["K"])
    for k, name in ((1, "lam = 1"), (2, "lam = 0")):
        worst = max(abs(lam[k][j]) / abs(lam[0][j]) for j in range(1, K + 1)); good = worst < 1e-9; ok &= good
        print(f"  {name}: largest |lam_j| / |front lam_j|, j = 1..{K}: {worst:.1e} {'ok' if good else 'FAIL'}")
    import csv
    rows = [r for r in csv.DictReader(open(os.path.join(ROOT, "solver", "newmath", "dot_slope.csv"))) if r["solution"] == "1" and r["block"] == "B"]; ref = float(rows[0]["a1_re"])
    miss = abs(lam[0][1].real - ref); good = miss < 2e-6; ok &= good
    print(f"  front a1 {lam[0][1].real:.7f} against dot_slope.csv {ref:.6f}: miss {miss:.1e} {'ok' if good else 'FAIL'}")
    print("PASS" if ok else "FAIL: a rate disagrees"); return int(not ok)


if __name__ == "__main__":
    if ARGS and ARGS[0] == "run": run(ARGS[1], ARGS[2])
    elif ARGS and ARGS[0] == "check": sys.exit(check(ARGS[1]))
    else: sys.exit(__doc__)
