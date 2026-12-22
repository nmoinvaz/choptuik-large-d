"""Inner selection at complex amplitude: the tuned multiplier S_1(x), x = A^2, continued holomorphically (#363).

At real A the harmonic -mu of every field is the conjugate of harmonic mu. Here the two are independent unknowns and
no conjugate or absolute value enters, so S_1 is a holomorphic function of A (and of x = A^2):
  * F = A sin(t) + sum_nu F_nu e^{i nu t}: F_{+-1} = +-A/(2i); F_nu and F_{-nu} (|nu| >= 3) are independent unknowns;
  * the lower lateral sum y- is integrated on its own ray arg xi = -3 pi/8 from its own series data, where
    inner_np.py takes conj(y+_{-mu}) (equal at real F, not holomorphic otherwise); the jump is J_mu = y+_mu - y-_mu;
  * <F^2> = sum_mu F_mu F_{-mu} (inner_np: sum |F_mu|^2); the de-mixing phase Pi keeps its imaginary part.
Tuning: S_nu = 0 for nu = +-3, ..., +-M (the harmonics |nu| > M are not in the model). Unknowns F_{+-3}, ..., F_{+-M}.
Level nu is a Newton solve in (F_nu, F_-nu) (a 2 x 2 complex system whose Jacobian is diagonal to 4e-4); the higher
levels are re-solved inside each evaluation (M = 5: hier.py's order, without its Schur and approach-radius steps).

Reading S_1. r_1 is the de-mixed harmonic-1 jump at xi_1 = 0.2 as inner_np.residual_demixed has it, and the tuned
conditions r_{+-nu} = 0 (nu >= 3) are exactly S_nu = 0. T(x) = r_1/(A c) with c the same quantity at A = 0.02 divided by
the stored series (so T = 1 + O(x)) is NOT the amplitude series' S_1/S_1^(1): at finite xi_1 the jump is S_1 times the
fast mode's own series in xi_1 (1 + c_1 xi_1^2 + ...), and the amplitude series' normalization differs from r_1's by a
factor in x (about e^{0.3 x} at small x). The zeros of T and of S_1 agree.

    python3 complex_amp.py --M=3 real A wf        tuned r_1 at real A
    python3 complex_amp.py --M=3 check            the checks of #363 with their mutations (exit 1 on a failure)
    python3 complex_amp.py --M=3 circle R [N]     continue from x = 1 along the real axis to R, then around |x| = R in
                                                  N steps (default 128); records to --out=FILE (jsonl)
Mutations (--mutate=NAME, each makes the check it targets fail):
    conj   y- = conj(y+_{-mu}) (non-holomorphic at complex A)      abs    <F^2> = sum |F_mu|^2
    norm   drops xi^{-2<F^2>} from the normalization (breaks the real-A reproduction)
"""
import os
import sys
import time
import json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import inner_np as I   # noqa: E402

W0 = I.W0
MUT = set()
NEV = [0]
T0 = time.time()
R1 = 0.2
RADII = (0.18, 0.2, 0.25)
TOL = 3e-10


def f2mean(Fh):
    if "abs" in MUT:
        return sum(abs(v) ** 2 for v in Fh.values())
    return sum(Fh[mu] * Fh[-mu] for mu in Fh)


class CInner(I.Inner):
    """I.Inner (holomorphic everywhere: the right-hand side, the series) with both lateral sums integrated"""

    def jumps2(self, r1s, r0=None, rtol=1e-12):
        phi = (np.pi / 2 + I.DELTA) / 2
        r0 = r0 or self.r0_for()
        J = int(1.2 / (2 * r0 * r0)) + 40
        sides = {}
        for sgn in (+1, -1):
            if sgn == -1 and "conj" in MUT:
                continue
            Y, jt, terr = self.series_at(r0 * np.exp(1j * sgn * phi), J=J)
            rprev = r0
            for r1 in sorted(r1s):
                Y = self.integrate(Y, "ray", rprev, r1, sgn * phi, rtol)
                rprev = r1
                sides[(sgn, r1)] = self.unpack(self.integrate(Y, "arc", sgn * phi, 0.0, r1, rtol))[0]
        res = {}
        for r1 in r1s:
            Dp = sides[(1, r1)]
            Dm = np.conj(Dp[::-1]) if "conj" in MUT else sides[(-1, r1)]
            res[r1] = Dp - Dm
        return res, (r0, jt, terr)


def Fh_make(A, v, M):
    """v: dict nu -> (F_nu, F_-nu) for odd nu = 3..M"""
    h = {1: A / 2j, -1: -A / 2j}
    for nu, (fp, fm) in v.items():
        h[nu], h[-nu] = fp, fm
    return h


def demixed(Fh, M, wf, r1s=RADII, NTH=64):
    """dict r1 -> dict nu -> complex residual r_nu (nu = +-1, +-3, ..., +-M), holomorphic in the harmonics"""
    NEV[0] += 1
    w = W0 * wf
    m = CInner(M, w, Fh)
    J, info = m.jumps2(tuple(r1s))
    th = 2 * np.pi * np.arange(NTH) / NTH
    kk = np.fft.fftfreq(NTH, 1 / NTH)
    Fth = sum(v * np.exp(1j * mu * th) for mu, v in Fh.items())
    F2h = np.fft.fft(Fth ** 2) / NTH
    Pi = np.fft.ifft(np.where(kk != 0, F2h / (1j * kk + (kk == 0)), 0)) * NTH / w
    F2 = f2mean(Fh)
    out = {}
    for r1, Jd in J.items():
        Jth = sum(Jd[k + m.L] * np.exp(1j * k * th) for k in range(-M, M + 1) if k % 2)
        q = np.fft.fft(Jth * np.exp(-Pi)) / NTH
        sc = np.exp(1 / (2 * r1 * r1)) * (1.0 if "norm" in MUT else r1 ** (-2 * F2))
        out[r1] = {nu: q[nu % NTH] * r1 ** (2j * nu * w) * sc / (2 * np.pi * abs(I.Kp(1j * nu * w)))
                   for nu in range(-M, M + 1) if nu % 2}
    return out


def seed_v(A, M):
    """F_{nu+2} = q A^2 F_nu (agent C's seed, as full_M.py), the same ratio for the -nu harmonics"""
    q = 0.0085 + 0.0011j
    v, last, lastm = {}, A / 2j, -A / 2j
    for nu in range(3, M + 1, 2):
        last, lastm = last * q * A * A, lastm * np.conj(q) * A * A
        v[nu] = (last, lastm)
    return v


def bad_of(r, M):
    return max(abs(r[R1][n]) for n in r[R1] if abs(n) >= 3) if M >= 3 else 0.0


class Tuner:
    """solves S_nu = 0, nu = +-3..+-M at fixed (A, wf); S_1 is read from the final evaluation (all radii)"""

    def __init__(self, M, wf):
        self.M, self.wf = M, wf
        self.Jd = {}                      # diagonal Jacobian per level (kept between solves)

    def evalr(self, A, v):
        return demixed(Fh_make(A, v, self.M), self.M, self.wf)

    def solve_level(self, A, v, nu, tol=TOL, maxit=10):
        """returns (v, F, r): F the level's residual pair, r the full residual dict of the final state"""
        def f(p):
            vv = dict(v)
            vv[nu] = (p[0], p[1])
            if nu < self.M:
                vv, _, r = self.solve_level(A, vv, nu + 2, tol)
            else:
                r = self.evalr(A, vv)
            return vv, np.array([r[R1][nu], r[R1][-nu]]), r
        p = np.array(v[nu], complex)
        vv, F, r = f(p)
        Jd = self.Jd.get(nu)
        for it in range(maxit):
            if np.abs(F).max() < tol:
                break
            improved = False
            for attempt in range(2):
                if Jd is None:
                    h = 1e-6 * max(abs(p).max(), 1e-3)
                    Jd = (f(p + h)[1] - F) / h
                step = -F / Jd
                lam = 1.0
                for _ in range(6):
                    vv2, F2, r2 = f(p + lam * step)
                    if np.abs(F2).max() < np.abs(F).max():
                        improved = True
                        break
                    lam /= 2
                if improved:
                    break
                Jd = None
            if not improved:
                break
            slow = np.abs(F2).max() > 0.1 * np.abs(F).max()
            p, vv, F, r = p + lam * step, vv2, F2, r2
            if slow:
                Jd = None
        self.Jd[nu] = Jd
        vv = dict(vv)
        vv[nu] = (p[0], p[1])
        return vv, F, r

    def tune(self, A, v0):
        v, F, r = self.solve_level(A, dict(v0), 3)
        return v, r, bad_of(r, self.M)


# ---------------- normalization against the stored series
SIGMA = None


def sigma_series(wf=1.0):
    global SIGMA
    if SIGMA is None:
        import glob
        for fn in glob.glob(os.path.join(HERE, "..", "inner_amp", "scan45J1250", "*.json")):
            r = json.load(open(fn))
            if abs(r["wf"] - wf) < 1e-9:
                SIGMA = [complex(float(a), float(b)) for a, b in r["sigma_str"]]
    return SIGMA


def ser(x, K=22):
    return sum(s * x ** k for k, s in enumerate(sigma_series()[:K + 1]))


def lin_coeff(M, wf):
    """c(r1): r_1 = c A (1 + sigma_1 x + ...) at A = 0.02, the stored series divided out"""
    A = 0.02
    v = {nu: (0j, 0j) for nu in range(3, M + 1, 2)}
    r = demixed(Fh_make(A, v, M), M, wf)
    return {r1: r[r1][1] / (A * ser(A * A)) for r1 in RADII}


def make_record(M, wf, x, A, v, r, cinfo, sec, evals):
    T = {str(r1): r[r1][1] / (A * cinfo[r1]) for r1 in RADII}
    Tm = {str(r1): r[r1][-1] / (A * cinfo[r1]) for r1 in RADII}
    c2 = lambda z: [float(z.real), float(z.imag)]
    return dict(x=c2(complex(x)), M=M, wf=wf, bad=float(bad_of(r, M)), evals=evals, sec=round(sec, 2),
                v={str(nu): [c2(p[0]), c2(p[1])] for nu, p in v.items()},
                T={k: c2(z) for k, z in T.items()}, Tm={k: c2(z) for k, z in Tm.items()})


def extrapolate(hist, x):
    """hist: [(x, u)] newest last, u = {nu: (F_nu/A, F_-nu/A)}; linear extrapolation in x (constant for one point)"""
    if len(hist) < 2:
        return hist[-1][1]
    (x1, u1), (x2, u2) = hist[-2], hist[-1]
    t = (x - x2) / (x2 - x1)
    return {nu: tuple(b + t * (b - a) for a, b in zip(u1[nu], u2[nu])) for nu in u2}


def continue_path(T, M, wf, xfun, ts, cinfo, v0=None, hist=None, out=None, max_halve=8, log=print):
    """continue the tuned solution through x = xfun(t), t in ts, halving a step in t up to max_halve times in a row.
    hist: [(x, u)] to start from. Returns (records, failure or None, hist)."""
    recs = []
    hist = list(hist or [])
    jh = []                                # (x, Jd3) for the Jacobian prediction
    queue = list(ts)
    halv = 0
    fail = None
    t_prev = None
    while queue:
        t = queue[0]
        x = complex(xfun(t))
        A = np.sqrt(x)
        if hist and abs(A - np.sqrt(hist[-1][0])) > abs(A + np.sqrt(hist[-1][0])):
            A = -A
        if hist:
            u = extrapolate(hist, x)       # u = F_nu/A is even in A and entire in x: no sign question
            guess = {nu: (p[0] * A, p[1] * A) for nu, p in u.items()}
        else:
            guess = v0(A)
        if len(jh) >= 2 and T.Jd.get(3) is not None:
            (xa, ja), (xb, jb) = jh[-2], jh[-1]
            tt = (x - xb) / (xb - xa)
            T.Jd[3] = jb * (jb / ja) ** tt
        n0, t0 = NEV[0], time.time()
        msg = ""
        try:
            v, r, bad = T.tune(A, guess)
            rec = make_record(M, wf, x, A, v, r, cinfo, time.time() - t0, NEV[0] - n0)
            ok = bad < 1e-7 and np.isfinite(rec["T"][str(R1)][0])
        except Exception as e:                                       # noqa: BLE001
            rec, ok, msg = None, False, repr(e)[:200]
        if ok:
            recs.append(rec)
            if out:
                out.write(json.dumps(dict(rec, t=float(t))) + "\n")
                out.flush()
            hist.append((x, {nu: (p[0] / A, p[1] / A) for nu, p in v.items()}))
            hist = hist[-2:]
            if T.Jd.get(3) is not None:
                jh.append((x, T.Jd[3]))
                jh = jh[-2:]
            queue.pop(0)
            t_prev = t
            halv = max(halv - 1, 0)
            log(f"   t {t:.5f} x {x:.4f}  |T| {abs(complex(*rec['T'][str(R1)])):.4e}  bad {rec['bad']:.1e}  "
                f"evals {rec['evals']}  {rec['sec']:.1f}s")
        else:
            if halv >= max_halve or t_prev is None:
                fail = dict(t=float(t), x=[x.real, x.imag], A=[A.real, A.imag], halvings=halv,
                            reason=(msg or (f"bad {rec['bad']:.1e}" if rec else "")),
                            last_u=({str(nu): [[z.real, z.imag] for z in p] for nu, p in hist[-1][1].items()} if hist else None),
                            Jd3=([[z.real, z.imag] for z in T.Jd[3]] if T.Jd.get(3) is not None else None))
                break
            queue.insert(0, (t_prev + t) / 2)
            halv += 1
            T.Jd.clear()
            jh = []
            log(f"   halving at t {t:.5f}: {msg or ('bad ' + format(rec['bad'], '.1e'))} (level {halv})")
    return recs, fail, hist


def circle(M, wf, R, N, out_path, log=print):
    """real axis from x = 1 to R (ratios <= 1.25), then x = R e^{i phi}, phi = 2 pi k/N; returns (records, failure)"""
    T = Tuner(M, wf)
    cinfo = lin_coeff(M, wf)
    out = open(out_path, "a") if out_path else None
    xs = [1.0]
    while xs[-1] * 1.25 < R:
        xs.append(xs[-1] * 1.25)
    xs.append(float(R)) if R > 1.0 else xs.__setitem__(0, float(R))
    recs, fail, hist = continue_path(T, M, wf, lambda t: t, xs, cinfo, v0=lambda A: seed_v(A, M), out=out, log=log)
    if fail:
        return recs, dict(fail, stage="real axis")
    r2, fail, hist = continue_path(T, M, wf, lambda t: R * np.exp(1j * t), [2 * np.pi * k / N for k in range(1, N + 1)],
                                   cinfo, hist=hist, out=out, log=log)
    if fail:
        fail["stage"] = "circle"
    return recs + r2, fail


# ---------------- checks
def check(M):
    """returns the list of (name, passed, detail)"""
    res = []
    wf = 1.0
    T = Tuner(M, wf)
    if M == 3:
        import nested
        A = 2.0
        F3, R, r3 = nested.inner(A, wf, (A / 2j) * (0.0532 + 0.0041j), R1)
        v, r, bad = T.tune(A, seed_v(A, M))
        d = max(abs(r[R1][1] - R) / abs(R), abs(v[3][0] - F3) / abs(F3), abs(v[3][1] - np.conj(F3)) / abs(F3))
        res.append(("1 real A = nested.py (r_1, F_3, F_-3 = conj F_3)", d < 1e-9, f"max relative difference {d:.2e} (bar 1e-9)"))
    x0, h = 1.6 + 0.9j, 0.01
    S, hist = {}, []
    for k, d in (("p", h), ("m", -h), ("ip", 1j * h), ("im", -1j * h)):
        x = x0 + d
        A = np.sqrt(x)
        g = seed_v(A, M) if not hist else {nu: (p[0] * A, p[1] * A) for nu, p in hist[-1].items()}
        v, r, bad = T.tune(A, g)
        hist.append({nu: (p[0] / A, p[1] / A) for nu, p in v.items()})
        S[k] = r[R1][1]
    dre = (S["p"] - S["m"]) / (2 * h)
    dim = (S["ip"] - S["im"]) / (2j * h)
    cr = abs(dre - dim) / abs(dre)
    res.append(("2 Cauchy-Riemann at x = 1.6+0.9i (central quotients along real and imaginary x, h = 0.01)", cr < 1e-3,
                f"|d_re - d_im|/|d_re| = {cr:.2e} (bar 1e-3), |dS/dx| = {abs(dre):.3e}"))
    return res


def main():
    global MUT
    argv = sys.argv[1:]
    MUT = {a.split("=")[1] for a in argv if a.startswith("--mutate=")}
    M = int([a for a in argv if a.startswith("--M=")][0].split("=")[1])
    outp = next((a.split("=", 1)[1] for a in argv if a.startswith("--out=")), None)
    args = [a for a in argv if not a.startswith("--")]
    cmd = args[0]
    if cmd == "real":
        A, wf = float(args[1]), float(args[2])
        T = Tuner(M, wf)
        v, r, bad = T.tune(A, seed_v(A, M))
        print(f"M {M} A {A} wf {wf}: r_1 {r[R1][1]:.8e}  |r_nu>=3| {bad:.1e}  "
              + " ".join(f"F{nu}/F1 {v[nu][0] / (A / 2j):.6f}" for nu in v) + f"  [{time.time() - T0:.0f} s, {NEV[0]} residuals]")
    elif cmd == "check":
        rows = check(M)
        for name, ok, det in rows:
            print(("PASS " if ok else "FAIL ") + name + ": " + det)
        sys.exit(0 if all(ok for _, ok, _ in rows) else 1)
    elif cmd == "circle":
        R = float(args[1])
        N = int(args[2]) if len(args) > 2 else 128
        recs, fail = circle(M, 1.0, R, N, outp)
        print("RESULT", json.dumps(dict(R=R, N=N, points=len(recs), failure=fail)))


if __name__ == "__main__":
    main()
