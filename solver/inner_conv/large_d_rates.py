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
    large_d_rates.py table SPEC ... | terms S pair front | meet S,S pair front | curves S,S pair front | test front --terms=60 | point front N | value front D     what the note's commands do (its section 7)
    large_d_rates.py direct DIR [--write] [--mutate=drop]     the pair solved at a finite D next to the meeting (mode_finite.py spectrum, its json files in DIR) against the derived one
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


class Lu:
    """LU of a matrix with its rows scaled to one; solve(b) takes the unscaled right side"""
    def __init__(f, A): f.sc = np.abs(A).max(1); f.lu = sl.lu_factor(A / f.sc[:, None])
    def solve(f, b): return sl.lu_solve(f.lu, b / f.sc)


def start_pair(A0, guess):
    """lam_0 and u_0 in float64 near the guess (inverse iteration, then bordered Newton steps), and the factored bordered operator"""
    n = A0.shape[0]; rng = np.random.default_rng(1); u = rng.standard_normal(n) + 1j * rng.standard_normal(n); lu = Lu(A0 + complex(guess) * np.eye(n))
    for it in range(6): u = lu.solve(u); u /= np.linalg.norm(u)
    lam = -(u.conj() @ (A0 @ u)); idx = int(np.argmax(np.abs(u))); u = u / u[idx]; B = np.zeros((n + 1, n + 1), complex); B[:n, :n] = A0 + lam * np.eye(n); B[:n, n] = u; B[n, idx] = 1; lu = Lu(B)
    for it in range(3):
        r = np.append((A0 + lam * np.eye(n)) @ u, 0); d = lu.solve(r); u = u - d[:n]; lam = lam - d[n]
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
                r = vec(md.full(0, Hy, Hz, lj), N); unit = np.abs(r).max() or 1.0; d = md.lu.solve(np.append(r / unit, 0)); step = float(np.abs(d).max()) * unit; U = unvec(d[:n], N, nm, unit)
                Hy = [midc(Hy[a] - U[0][a], N) for a in range(nm)]; Hz = [midc(Hz[a] - U[1][a], N) for a in range(nm)]; lj = acb((lj.real - d[n].real * unit).mid(), (lj.imag - d[n].imag * unit).mid()); top = max(top, step)
                if step < tol * top or step < tol: break
                if lastc is not None and step > 0.5 * lastc and it > 3: break
                lastc = step
        else:
            zero = [acb_series([0], N) for _ in range(nm)]; known = md.full(j, zero, zero, 0); Hy, Hz, lj = zero, zero, acb(0)
            for it in range(80):
                Rt = md.top(j, Hy, Hz, lj); r = vec([[known[p][a] + Rt[p][a] for a in range(nm)] for p in (0, 1)], N); unit = np.abs(r).max() or 1.0; d = md.lu.solve(np.append(r / unit, 0)); step = float(np.abs(d).max()) * unit; U = unvec(d[:n], N, nm, unit)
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


DATA = os.path.join(HERE, "data"); HEAD = ["solution", "rate", "order", "re", "im", "agree", "sing", "terms", "M", "J", "a", "M2", "J2", "a2"]
FLAG = {v[2:] for v in sys.argv[1:] if v.startswith("--") and "=" not in v}


def resum():
    global mp, mpf, mpc, P
    import large_d_period as P
    from mpmath import mp, mpf, mpc
    mp.dps = P.DPS


def table():
    """data/large_d_rates.csv from runs of `run`: SOL:RATE:SING:TERMS:A.json:INDEX[:B.json:INDEX], RATE a name, INDEX the target of the file (0 for the first); every order is written, TERMS is the number that `meet` and `curves` use"""
    resum(); out = []
    for v in ARGS[1:]:
        k, name, sing, terms, fa, ia, *rest = v.split(":"); a = json.load(open(fa)); b = json.load(open(rest[0])) if rest else None; ib = int(rest[1]) if rest else 0
        for j, (re, im) in enumerate(a["lam"][int(ia)]):
            agree = ""
            if b and j < len(b["lam"][ib]):
                x, y = mpc(mpf(re), mpf(im)), mpc(mpf(b["lam"][ib][j][0]), mpf(b["lam"][ib][j][1])); agree = f"{float(abs(x - y) / abs(x)):.1e}" if x != 0 else ""
            ar = a["args"]; br = b["args"] if b else {}
            out.append([k, name, j, re, im, agree, sing, terms, ar["M"], ar["J"], ar.get("a", ""), br.get("M", ""), br.get("J", ""), br.get("a", "")])
    with open(os.path.join(DATA, KW.get("csv", "large_d_rates.csv")), "w", newline="") as h:
        import csv; csv.writer(h, lineterminator="\n").writerows([HEAD] + out)
    print(len(out), "coefficients")


def coefficients(rows, name, part="re"):
    return [mpf(r[part]) for r in rows if r["rate"] == name]


class Rate:
    """a rate's series, resummed as large_d_period.Period does: cut along e <= -A and e >= 1, z-map, five fractions [N/2, N/2 - 1 - m], their median and relative range"""
    def __init__(s, l, A, mutate=None):
        mp.dps = P.DPS; s.A = mpf(A); N = len(l); l = list(l)
        if mutate == "drop": l[2] = mpf(0)
        if mutate == "swap": l[4], l[5] = l[5], l[4]
        if mutate == "sing": s.A *= -mpf("0.2")
        c = P.recast(l, s.A); s.F = [P.fraction(c, N // 2, N - 1 - N // 2 - m) for m in range(5)]

    def all(s, D):
        e = 1 / (mpf(D) - 2); t = mp.sqrt((e + s.A) / ((1 - e) * s.A)); z = (t - 1) / (t + 1); at = lambda a: sum(x * z ** i for i, x in enumerate(a))
        return [at(p) / at(q) for p, q in s.F]

    def __call__(s, D):
        r = sorted(s.all(D), key=lambda x: x.real); return r[2], abs(r[-1] - r[0]) / abs(r[2])


def point(rows, name, top):
    """l_j / l_(j-1) = n_s (1 - (1 + g)/j + ...): p unknowns through the last p ratios, p = 3..7, as large_d_period.point"""
    from mpmath import matrix, lu_solve
    mp.dps = P.DPS; w = coefficients(rows, name)[: top + 1]; got = []
    for last in (len(w) - 5, len(w) - 3, len(w) - 1):
        for p in range(3, 8):
            G, b = matrix(p, p), matrix(p, 1)
            for i in range(p):
                j = last - i; b[i] = w[j] / w[j - 1]
                for q in range(p): G[i, q] = mpf(1) / mpf(j) ** q
            x = lu_solve(G, b); got.append((float(x[0]), float(-x[1] / x[0] - 1)))
    got.sort(); n = [g[0] for g in got]; g = sorted(g[1] for g in got)
    print(f"{name}, orders to {len(w) - 1}: n = {n[7]:.4f} ({n[0]:.4f} to {n[-1]:.4f}), D = {n[7] + 2:.4f}, exponent {g[7]:.4f} ({g[0]:.4f} to {g[-1]:.4f})")


def stored_gamma():
    """one row per D of hp/data/gamma_all.csv: the highest M, with its stored error where there is one"""
    import csv
    best = {}
    for r in csv.DictReader(open(os.path.join(ROOT, "hp", "data", "gamma_all.csv"))):
        if r["D"] not in best or int(r["M"]) > int(best[r["D"]]["M"]): best[r["D"]] = r
    return sorted(best.values(), key=lambda r: float(r["D"]))


def test(rate, name):
    """gamma = 1/lam of the derived series against every stored gamma, by bins of D"""
    out = []; bins = [(1e9, 100), (100, 20), (20, 10), (10, 6), (6, 5), (5, 4), (4, 3.5), (3.5, 3.3), (3.3, 3.0)]
    for r in stored_gamma():
        D = r["D"]
        if float(D) <= 3.0001: continue
        v, sp = rate(D); g = 1 / v.real; S = mpf(r["gamma"]); out.append([D, r["M"], r["kind"], r["gamma"], r["err"], P.nstr(g, 18), f"{float(abs(g / S - 1)):.2e}", f"{float(sp):.1e}"])
    for hi, lo in bins:
        rows = [o for o in out if lo <= float(o[0]) < hi]
        if rows: print(f"  D {lo:g} to {hi:g}: {len(rows):3d} points, largest miss {max(float(o[6]) for o in rows):.1e}, largest spread {max(float(o[7]) for o in rows):.1e}")
    return out


def pair_series(rows, name):
    """trace T = 2 Re lam and determinant P = lam conj(lam) of a complex pair, as series in e (real coefficients)"""
    mp.dps = P.DPS; l = [mpc(mpf(r["re"]), mpf(r["im"])) for r in rows if r["rate"] == name]
    return [2 * x.real for x in l], [sum((l[i] * l[j - i].conjugate() for i in range(j + 1)), mpc(0)).real for j in range(len(l))]


def singular(w, top=None):
    """n_s of a series from the last ratios: l_j / l_(j-1) = n_s (1 - (1 + g) / j), three unknowns through the last three ratios"""
    from mpmath import matrix, lu_solve
    w = w[: top + 1] if top else w; out = []
    for last in (len(w) - 3, len(w) - 1):
        G, b = matrix(3, 3), matrix(3, 1)
        for i in range(3):
            j = last - i; b[i] = w[j] / w[j - 1]
            for q in range(3): G[i, q] = mpf(1) / mpf(j) ** q
        out.append(lu_solve(G, b)[0])
    return out


def esym(series):
    """elementary symmetric polynomials of the given series (lists of numbers), as series truncated to the shortest"""
    N = min(len(x) for x in series); E = [[mpc(1)] + [mpc(0)] * (N - 1)] + [[mpc(0)] * N for _ in series]
    for x in series:
        for k in range(len(series), 0, -1):
            E[k] = [E[k][j] + sum((E[k - 1][i] * x[j - i] for i in range(j + 1)), mpc(0)) for j in range(N)]
    return [[c.real for c in E[k]] for k in range(1, len(series) + 1)]


class Block:
    """a set of rates, the pair c +- i s with its conjugate series and the real ones, through the elementary symmetric functions of the
    whole set; each function is resummed by five fractions and the m-th fractions of all give the m-th set of rates"""
    def __init__(s, rows, pair, reals=(), mutate=None):
        mp.dps = P.DPS; s.mutate = mutate; sg = mpf(rows[0]["sing"]); s.A = -1 / sg
        lam = [mpc(mpf(r["re"]), mpf(r["im"])) for r in rows if r["rate"] == pair]; N = len(lam)
        if mutate == "drop": lam[2] = mpc(0)
        series = [lam, [x.conjugate() for x in lam]] + [[mpc(mpf(r["re"])) for r in rows if r["rate"] == nm][:N] for nm in reals]
        s.names = [pair, pair + "*"] + list(reals); s.N = min(len(x) for x in series); s.cache = {}; s.single = mutate == "single"
        s.E = [Rate(c, s.A, mutate) for c in esym(series)]; s.L = Rate(lam, s.A, None) if s.single else None

    def sets(s, D):
        """per fraction m, the roots of x^n - e1 x^(n-1) + e2 x^(n-2) - ... sorted by real part then imaginary part"""
        from mpmath import polyroots
        if s.single:
            v = s.L.all(D); return [sorted([x, x.conjugate()], key=lambda z: (z.real, z.imag)) for x in v]
        es = [r.all(D) for r in s.E]; out = []
        for m in range(5):
            c = [mpf(1)] + [(-1) ** (k + 1) * es[k][m] for k in range(len(es))]
            out.append(sorted(polyroots(c, maxsteps=200, extraprec=100), key=lambda z: (z.real, z.imag)))
        return out

    def sq(s, D, m=2):
        """minus a quarter of the squared difference of the pair's two roots, the two with the largest real parts: the squared swing, and minus the square of half the gap once they are real"""
        if D not in s.cache: s.cache[D] = s.sets(D)
        r = s.cache[D][m]; return -((r[-1] - r[-2]) ** 2 / 4).real

    def meeting(s, lo=2.5, hi=120, m=2):
        """the largest D below hi where sq changes sign, by a scan down in steps of 1/4 and bisection"""
        D1 = mpf(hi); f1 = s.sq(D1, m)
        for D in [mpf(hi) - 0.25 * i for i in range(1, int((hi - lo) * 4))]:
            f0 = s.sq(D, m)
            if f0 * f1 < 0:
                a, b = D, D1
                for _ in range(60): c = (a + b) / 2; a, b = (c, b) if s.sq(c, m) * s.sq(a, m) > 0 else (a, c)
                return (a + b) / 2
            D1, f1 = D, f0
        return None


def reference(sol):
    """the meeting D of a solution: for 2 to 5 from fits through solved rows on both sides (dot_slope_meet.csv), above from the drawn curves (dots_move.py meet)"""
    import csv, subprocess
    for r in csv.DictReader(open(os.path.join(HERE, "..", "newmath", "dot_slope_meet.csv"))):
        if int(r["solution"]) == sol: return float(r["D_meet_solved"]), "fit"
    out = subprocess.run([sys.executable, os.path.join(HERE, "..", "newmath", "dots_move.py"), "meet"], capture_output=True, text=True).stdout
    for l in out.splitlines():
        if l.startswith(f"solution {sol}: D "): return float(l.split()[3].rstrip(",")), "curve"
    return None, "none"


def meet(rows, sol, pair, reals):
    """the meeting D from the five fractions of a block against the reference, and the squared swing at the stored rows"""
    import csv
    rows = [r for r in rows if int(r["solution"]) == sol and int(r["order"]) < int(r["terms"])]; ref, how = reference(sol)
    b = Block(rows, pair, reals, MUT or None); lo, hi = (ref * 0.7, ref * 1.5) if ref else (3, 120)
    found = [b.meeting(lo, hi, m) for m in range(5)]; ok = all(x is not None for x in found); out = []
    if ok:
        v = sorted(float(x) for x in found); med = v[2]; spread = v[-1] - v[0]; miss = med - ref if ref else None
        say(f"solution {sol}: meeting D {med:.4f} (five fractions {v[0]:.4f} to {v[-1]:.4f}), {how} {ref}, miss {miss:+.4f}")
        out = [sol, pair + "+" + "+".join(reals), len(b.names), f"{med:.4f}", f"{spread:.4f}", ref, how, f"{miss:+.4f}"]
    else: say(f"solution {sol}: no sign change of the squared swing between D {lo:.1f} and {hi:.1f} in some fraction")
    stored = {}                                                 # at each D the block whose known modes come out best
    for r in sorted(csv.DictReader(open(os.path.join(HERE, "..", "newmath", "chain_finite_pairs.csv"))), key=lambda r: float(r["known_modes_off_by"])):
        if int(r["solution"]) == sol and r["kind"] in ("pair", "real"): stored.setdefault(float(r["D"]), float(r["sq"]))
    worst = 0
    for D, q in sorted(stored.items(), reverse=True):
        d = float(b.sq(mpf(D), 2)) - q; worst = max(worst, abs(d)); say(f"  stored D {D}: sq {q:+.9f}, derived {q + d:+.9f}, miss {d:+.1e}")
    return out, ok and abs(miss) <= float(KW.get("tol", 0.03)), worst


def direct(folder):
    """the pair solved at a finite D next to the meeting (mode_finite.py spectrum, its json files) against the derived block, and the meeting between two solved D"""
    import csv, glob, json, re
    resum(); rows = list(csv.DictReader(open(os.path.join(DATA, "large_d_rates.csv")))); blocks, out, bad = {}, [], 0
    for f in sorted(glob.glob(os.path.join(folder, "s*_D*.json"))):
        sol, D = re.match(r"s(\d+)_D([\d.]+)_", os.path.basename(f)).groups(); j = json.load(open(f)); sol = int(sol)
        L = sorted((complex(*x) if isinstance(x, (list, tuple)) else complex(x) for x in j["list"]), key=lambda z: z.real); a, b = [z for z in L if z.real > 1.02][1:3]   # after the front, the lowest growing rate
        q = -((a - b) ** 2 / 4).real; known = max(j["known"].values())
        if sol not in blocks: blocks[sol] = Block([r for r in rows if int(r["solution"]) == sol and int(r["order"]) < int(r["terms"])], "pair", ["front"], MUT or None)
        d = float(blocks[sol].sq(mpf(D))); miss = d - q; ok = abs(miss) < 1e-6; bad += not ok
        say(f"{'ok  ' if ok else 'FAIL'} solution {sol}, D {D}, J {j['J']} M {j['M']}: {'swinging' if q > 0 else 'two real rates'}, sq {q:+.6e}, derived {d:+.6e}, miss {miss:+.1e}")
        out.append([sol, D, j["M"], j["J"], f"{known:.1e}", f"{a.real:.9f}", f"{abs(a.imag):.9f}", f"{b.real:.9f}", f"{q:.6e}", f"{d:.6e}", f"{miss:.1e}"])
    if "write" in FLAG:
        with open(os.path.join(DATA, "large_d_rates_direct.csv"), "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(["solution", "D", "M", "J", "known_modes_off_by", "rate1_re", "rate1_im", "rate2_re", "sq", "derived_sq", "miss"]); w.writerows(out)
    say("PASS" if out and not bad else "FAIL"); return 0 if out and not bad else 1


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else ""
    if cmd == "run": run(ARGS[1], ARGS[2])
    elif cmd == "check": sys.exit(check(ARGS[1]))
    elif cmd == "table": table()
    elif cmd == "direct": sys.exit(direct(ARGS[1]))
    elif cmd == "curves":
        import csv; resum(); rows = list(csv.DictReader(open(os.path.join(DATA, KW.get("csv", "large_d_rates.csv")))))
        out = []; step = float(KW.get("ds", 0.004))
        for sol in (int(x) for x in ARGS[1].split(",")):
            b = Block([r for r in rows if int(r["solution"]) == sol and int(r["order"]) < int(r["terms"])], ARGS[2], ARGS[3].split(",") if len(ARGS) > 3 else [])
            for i in range(1, int(0.2 / step)):
                s = i * step; D = 2 + mpf(sol) / s; q = sorted(float(b.sq(D, m)) for m in range(5))
                out.append([sol, f"{s:.4f}", f"{float(D):.6f}", f"{q[2]:.10e}", f"{q[-1] - q[0]:.2e}"])
            say(f"solution {sol}: {len(out)} rows")
        with open(os.path.join(DATA, "large_d_rates_curves.csv"), "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(["solution", "s", "D", "sq", "fraction_range"]); w.writerows(out)
    elif cmd == "terms":
        import csv; resum(); rows = list(csv.DictReader(open(os.path.join(DATA, KW.get("csv", "large_d_rates.csv")))))
        sol = int(ARGS[1]); rows = [r for r in rows if int(r["solution"]) == sol]; reals = ARGS[3].split(",") if len(ARGS) > 3 else []; ref, how = reference(sol); out = []
        for n in (int(x) for x in KW.get("Ns", "21,26,31,36,41,46,51").split(",")):
            b = Block([r for r in rows if int(r["order"]) < n], ARGS[2], reals); found = [b.meeting(ref * 0.7, ref * 1.5, m) if ref else b.meeting(3, 120, m) for m in range(5)]
            if any(x is None for x in found): say(f"solution {sol}, {n} terms: no sign change in some fraction"); out.append([sol, n, "none", ""]); continue
            v = sorted(float(x) for x in found); out.append([sol, n, f"{v[2]:.4f}", f"{v[-1] - v[0]:.4f}"]); say(f"solution {sol}, {n} terms: meeting {v[2]:.4f}, five fractions {v[0]:.4f} to {v[-1]:.4f}")
        if any(r[2] != "none" for r in out): say(f"smallest spread: {min((r for r in out if r[2] != 'none'), key=lambda r: (float(r[3]), -r[1]))[1]} terms (a tie to four places goes to more terms)")
        if "write" in FLAG and out:
            path = os.path.join(DATA, "large_d_rates_terms.csv"); new = not os.path.exists(path)
            with open(path, "a", newline="") as h:
                w = csv.writer(h, lineterminator="\n")
                if new: w.writerow(["solution", "terms", "meeting_D", "fraction_range"])
                w.writerows(out)
    elif cmd == "meet":
        import csv; resum(); rows = list(csv.DictReader(open(os.path.join(DATA, KW.get("csv", "large_d_rates.csv")))))
        out = []; fail = False
        for sol in (int(x) for x in ARGS[1].split(",")):
            o, ok, worst = meet(rows, sol, ARGS[2], ARGS[3].split(",") if len(ARGS) > 3 else [])
            if o: out.append(o + [f"{worst:.1e}"])
            if not ok: fail = True; say(f"FAIL: solution {sol} meeting not within {KW.get('tol', 0.03)} of the reference")
        if "write" in FLAG and out:
            path = os.path.join(DATA, KW.get("meetcsv", "large_d_rates_meet.csv")); new = not os.path.exists(path)
            with open(path, "a", newline="") as h:
                w = csv.writer(h, lineterminator="\n")
                if new: w.writerow(["solution", "block", "rates", "meeting_D", "fraction_range", "reference_D", "reference_kind", "miss", "worst_sq_miss_at_stored_rows"])
                w.writerows(out)
        sys.exit(1 if fail else 0)
    elif cmd in ("value", "point", "test"):
        import csv; resum(); rows = list(csv.DictReader(open(os.path.join(DATA, KW.get("csv", "large_d_rates.csv"))))); name = ARGS[1]; sing = [r["sing"] for r in rows if r["rate"] == name][0]
        if cmd == "point": point(rows, name, int(ARGS[2]) if len(ARGS) > 2 else 999)
        else:
            rate = Rate(coefficients(rows, name)[: int(KW.get("terms", 9999))], -1 / mpf(sing), KW.get("mutate"))
            if cmd == "value":
                for D in ARGS[2:]: v, sp = rate(D); print(f"{name} D {D}: lam {P.nstr(v.real, 20)}, gamma {P.nstr(1 / v.real, 20)}, spread {float(sp):.1e}")
            else:
                out = test(rate, name)
                if "write" in FLAG:
                    import csv; path = os.path.join(DATA, "large_d_rates_gamma_test.csv"); head = ["D", "M", "kind", "stored", "stored_error", "derived", "miss", "spread", "terms"]
                    keep = [r for r in csv.reader(open(path))][1:] if os.path.exists(path) else []; keep = [r for r in keep if r[-1] != KW.get("terms", "all")]
                    csv.writer(open(path, "w", newline=""), lineterminator="\n").writerows([head] + keep + [o + [KW.get("terms", "all")] for o in out])
                bad = [o for o in out if float(o[0]) >= 10 and float(o[6]) > 1e-9]
                if bad: print(f"FAIL: {len(bad)} stored points at D >= 10 miss by more than 1e-9, the largest {max(float(o[6]) for o in bad):.1e} at D {max(bad, key=lambda o: float(o[6]))[0]}"); sys.exit(1)
                print("PASS: every stored point at D >= 10 is within 1e-9")
    else: sys.exit(__doc__)
