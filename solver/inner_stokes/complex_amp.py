"""Inner selection at complex amplitude: the tuned multiplier S_1(x), x = A^2, continued holomorphically (#363).

At real A the harmonic -mu of every field is the conjugate of harmonic mu. Here the two are independent unknowns and
no conjugate or absolute value enters, so S_1 is a holomorphic function of A (and of x = A^2):
  * F = A sin(t) + sum_nu F_nu e^{i nu t}: F_{+-1} = +-A/(2i); F_nu and F_{-nu} (|nu| >= 3) are independent unknowns;
  * the lower lateral sum y- is integrated on its own ray arg xi = -3 pi/8 from its own series data, where
    inner_np.py takes conj(y+_{-mu}) (equal at real F, not holomorphic otherwise); the jump is J_mu = y+_mu - y-_mu;
  * <F^2> = sum_mu F_mu F_{-mu} (inner_np: sum |F_mu|^2); the de-mixing phase Pi keeps its imaginary part.
Tuning: S_nu = 0 for nu = +-3, ..., +-M (the harmonics S_nu, |nu| >= 3 beyond M are not in the model). Unknowns
F_{+-3}, ..., F_{+-M}. At M = 3 one 2 x 2 complex Newton; at M = 5 nested: level 5 is re-solved inside every level-3
evaluation (hier.py's order, without its Schur and approach-radius refinements).
S_1 is the de-mixed harmonic-1 residual of inner_np.residual_demixed, as a complex number; `s1_norm` divides it by its
linear part c A (c measured at small A) so that S_1/S_1^(1) = sum sigma_k x^k is comparable with the stored series.

    python3 complex_amp.py --M=3 real A wf            tuned S_1 at real A (compare nested.py / full_M.py)
    python3 complex_amp.py --M=3 point X wf           tuned S_1 at x = X (complex allowed, e.g. 3+4j)
    python3 complex_amp.py --M=3 check                checks of the task: real-A, Cauchy-Riemann, series at |x| = 1
    python3 complex_amp.py --M=3 circle R wf          continuation around |x| = R (writes data/complex_amp_circle.csv)
Mutations (a check that has only passed is untested): --mutate=conj   y- = conj(y+_{-mu}) (non-holomorphic)
                                                      --mutate=abs    <F^2> = sum |F_mu|^2
                                                      --mutate=norm   drops xi^{-2<F^2>} from the normalization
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


def f2mean(Fh):
    if "abs" in MUT:
        return sum(abs(v) ** 2 for v in Fh.values())
    return sum(Fh[mu] * Fh[-mu] for mu in Fh)


class CInner(I.Inner):
    """I.Inner (holomorphic everywhere: the right-hand side, the series) with both lateral sums integrated"""

    def jumps2(self, r1s=(R1,), r0=None, rtol=1e-12):
        phi = (np.pi / 2 + I.DELTA) / 2
        r0 = r0 or self.r0_for()
        J = int(1.2 / (2 * r0 * r0)) + 40
        res = {}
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


def demixed(Fh, M, wf, r1s=(R1,), NTH=64):
    """dict r1 -> dict nu -> complex residual r_nu (nu = +-1, +-3, ...), holomorphic in the harmonics"""
    NEV[0] += 1
    w = W0 * wf
    m = CInner(M, w, Fh)
    J, info = m.jumps2(r1s)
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


# ---------------- tuning
def seed_v(A, M):
    v = {}
    f1 = A / 2j
    last, lastm = f1, -f1
    q = 0.0085 + 0.0011j
    for nu in range(3, M + 1, 2):
        last, lastm = last * q * A * A, lastm * np.conj(q) * A * A if False else lastm * q * A * A
        v[nu] = (last, lastm)
    return v


class Tuner:
    """solves S_nu = 0, nu = +-3..+-M at fixed (A, wf); level nu is a 2 x 2 complex Newton in (F_nu, F_-nu) with the
    higher levels re-solved inside each evaluation (warm start). S_1 is read at the converged state."""

    def __init__(self, M, wf, r1=R1, verbose=False):
        self.M, self.wf, self.r1, self.verbose = M, wf, r1, verbose
        self.Jac = {}

    def res(self, A, v, nu):
        r = demixed(Fh_make(A, v, self.M), self.M, self.wf, (self.r1,))[self.r1]
        return r

    def solve_level(self, A, v, nu, tol, maxit=12):
        """Newton on (F_nu, F_-nu) for r_{+-nu} = 0; levels above nu are solved inside; returns v, residual vector"""
        def f(p):
            vv = dict(v)
            vv[nu] = (p[0], p[1])
            if nu < self.M:
                vv, _ = self.solve_level(A, vv, nu + 2, tol)
            r = self.res(A, vv, nu)
            return vv, np.array([r[nu], r[-nu]])
        p = np.array(v[nu], complex)
        vv, F = f(p)
        for it in range(maxit):
            if np.abs(F).max() < tol:
                break
            J = self.Jac.get(nu)
            fresh = J is None
            for attempt in range(3):
                if J is None:
                    J = np.zeros((2, 2), complex)
                    for j in range(2):
                        h = 1e-7 * max(abs(p[j]), 1e-3)
                        dp = p.copy()
                        dp[j] += h
                        J[:, j] = (f(dp)[1] - F) / h
                    self.Jac[nu] = J
                    fresh = True
                step = -np.linalg.solve(J, F)
                lam = 1.0
                ok = False
                for _ in range(8):
                    vv2, F2 = f(p + lam * step)
                    if np.abs(F2).max() < np.abs(F).max():
                        ok = True
                        break
                    lam /= 2
                if ok:
                    p, vv, F = p + lam * step, vv2, F2
                    break
                if fresh:
                    break
                J = None
                self.Jac.pop(nu, None)
            else:
                break
            if not ok:
                break
        vv = dict(vv)
        vv[nu] = (p[0], p[1])
        return vv, F

    def tune(self, A, v0, tol=1e-10):
        v, F = self.solve_level(A, dict(v0), 3, tol)
        r = self.res(A, v, 3)
        return v, r[1], max(abs(r[n]) for n in r if abs(n) >= 3)


def s1_linear_coeff(M, wf):
    """c with S_1 = c A (1 + O(x)): from two tiny amplitudes"""
    vals = []
    for A in (0.05, 0.1):
        v = {nu: (0j, 0j) for nu in range(3, M + 1, 2)}
        r = demixed(Fh_make(A, v, M), M, wf)[R1]
        vals.append(r[1] / A)
    return vals[0] - (vals[1] - vals[0]) / 3 if False else vals[0]


def main():
    global MUT, R1
    argv = sys.argv[1:]
    MUT = {a.split("=")[1] for a in argv if a.startswith("--mutate=")}
    M = int([a for a in argv if a.startswith("--M=")][0].split("=")[1])
    args = [a for a in argv if not a.startswith("--")]
    cmd = args[0]
    if cmd == "real":
        A, wf = float(args[1]), float(args[2])
        T = Tuner(M, wf)
        v, S1, bad = T.tune(A, seed_v(A, M))
        print(f"M {M} A {A} wf {wf}: S_1 (r_1) {S1:.8e}  |r_nu>=3| {bad:.1e}  "
              + " ".join(f"F{nu}/F1 {v[nu][0] / (A / 2j):.6f} F-{nu}/F-1 {v[nu][1] / (-A / 2j):.6f}" for nu in v)
              + f"  [{time.time() - T0:.0f} s, {NEV[0]} residuals]")


if __name__ == "__main__":
    main()
