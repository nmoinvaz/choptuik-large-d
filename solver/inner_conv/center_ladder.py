#!/usr/bin/env python3
"""center_ladder.py: a mode_second.py center from a state of ladder_newton.cpp (D = infinity, series in v = u/(u + a)), refined in double-double (#361, #1326).

    center_ladder.py STATE.txt OUT.json --rho=1/60 [--J=130] [--Mc=121] [--cut=K] [--Jb=90] [--Mb=49] [--tj=0.7] [--window=12] [--its=20] [--tol=1e-24] [--keep=K] [--off=d] [--mutate=sign|jac|omega]

STATE may also be a center this program wrote (OUT.json, or the OUT.json.part kept after every step), to go on from it.
STATE: "M J a", omega, then for each power of v the re and im of the harmonics mu = 1, 3, ..., M of Y and then of Z (only Y and omega are used).

1. u = a v/(1 - v), so the coefficient of u^j in v^k is C(j-1, k-1) (-1)^(j-k) a^-j.  The sums are exact: the state's decimals times 2^-192 as integers.  A
   coefficient of u^j needs the powers of v up to j only.  --cut=K drops the state's powers of v above K first.
2. Newton on F = (2j+1+i mu w) Y - c Z(Y, w) for j <= J, odd |mu| <= Mc, with Y_(J+1) = 0.  The state's harmonics above M start at 0.  F is formed in 192-bit fixed
   point (mode_dd.fields); the correction comes from a float64 LU of mode_second.py's block (Jb, Mb) at lambda = 0 (the linearization), bordered with d/dw and the
   phase condition (at the radial scaling --tj, a similarity that
   lowers its condition number), and outside that block from the diagonal.  The LU is formed once; Anderson mixing over the last --window steps speeds up its linear convergence.  Y is stored as two floats a part.

--keep=K leaves omega and the harmonics mu <= K as the state has them and corrects the others from the diagonal alone, without a linearization: for a state
whose low harmonics are already better than the linearization can solve for.  Exit 0 then asks the largest |F| above K alone to be below --tol.

Prints the size of every residual.  Exit 0 when the largest |F_(j,mu)| (scaled by rho^j) is below --tol, else 1.
--mutate=sign leaves the alternating sign out of step 1; jac solves with the block of another omega (w + 0.3), which no longer is the linearization, without mixing; omega keeps
omega at its value plus 1e-6.  Each must end with exit 1.  A state is already exact inside the block, so jac shows only from a start that is off there:
--off=d adds d to the starting omega, which the right linearization takes back."""
import json
import sys
import time
from fractions import Fraction
from math import comb

import numpy as np
import scipy.linalg as sl
from flint import fmpz, fmpz_poly

import mode_dd as D
import mode_second as S

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
mutate = kw.get("mutate", "")
P, ONE, JN, MF = D.P, D.ONE, D.JN, D.MF


def say(*a):
    print(*a, flush=True)


def fx(x):
    """a Fraction as an integer times 2^-P, floored"""
    return fmpz((x.numerator << P) // x.denominator)


def read_state(path):
    t = open(path).read().split()
    M, J, a = int(t[0]), int(t[1]), Fraction(float(t[2]))
    w = Fraction(t[3])
    K = (M + 1) // 2
    assert len(t) == 4 + (J + 1) * 4 * K, "state: wrong length"
    x = t[4:]
    Y = [[(Fraction(x[4 * K * k + 2 * i]), Fraction(x[4 * K * k + 2 * i + 1])) for i in range(K)] for k in range(J + 1)]
    return M, J, a, w, Y


def to_u(Yv, a, rho, J):
    """Y[j][i] (re, im) as integers times 2^-P: the coefficient of u^j times rho^j of harmonic mu = 2i + 1; also the largest cancellation, in digits"""
    K = len(Yv[0])
    sign = 1 if mutate == "sign" else -1
    fixed = [[(fx(re), fx(im)) for re, im in row] for row in Yv]
    out = [[fixed[0][i] for i in range(K)]]
    lost = 0.0
    x = rho / a
    for j in range(1, J + 1):
        xj = x ** j
        row = []
        cs = [comb(j - 1, k - 1) * sign ** (j - k) for k in range(1, min(j, len(Yv) - 1) + 1)]
        for i in range(K):
            parts = []
            for p in (0, 1):
                terms = [fixed[k][i][p] * c for k, c in enumerate(cs, 1)]
                total = sum(terms, fmpz(0))
                if i == 0 and total:
                    big = max(abs(int(t)) for t in terms)
                    lost = max(lost, (big.bit_length() - abs(int(total)).bit_length()) * 0.30103)
                parts.append(fmpz((int(total) * xj.numerator) // xj.denominator))
            row.append(tuple(parts))
        out.append(row)
    return out, lost


class Field:
    """Y as fixed-point integers for j <= J and |mu| <= MF, and omega; what mode_dd.fields reads"""

    def __init__(s, rho, om, J, Mc):
        s.rho, s.J, s.Mc = rho, J, Mc
        s.set_omega(om)
        s.re = [[fmpz(0)] * (2 * MF + 1) for _ in range(J + 2)]
        s.im = [[fmpz(0)] * (2 * MF + 1) for _ in range(J + 2)]

    def set_omega(s, om):
        s.om = om
        s.Om = fx(om)

    def put(s, j, mu, re, im):
        """Y_(j,mu) and its conjugate at -mu: the field is real"""
        s.re[j][MF + mu], s.im[j][MF + mu] = re, im
        s.re[j][MF - mu], s.im[j][MF - mu] = re, -im

    @property
    def Y(s):
        return [D.Row(fmpz_poly(a), fmpz_poly(b)) for a, b in zip(s.re, s.im)]


def residual(C):
    """F_(j,mu) = (2j+1+i mu w) Y - G for j <= J, mu = 1, 3, ..., Mc, as complex float64 rounded from the integers, and the fields' rows"""
    c, W, G = D.fields(C, C.J + 1, "")
    F = np.zeros((C.J + 1, (C.Mc + 1) // 2), complex)
    scale = 2.0 ** -P
    for j in range(C.J + 1):
        gr, gi = G[j].coeffs()
        for i, mu in enumerate(range(1, C.Mc + 1, 2)):
            yr, yi = C.re[j][MF + mu], C.im[j][MF + mu]
            w = fmpz(mu) * C.Om
            re = (2 * j + 1) * yr - ((w * yi) >> P) - gr[MF + mu]
            im = (2 * j + 1) * yi + ((w * yr) >> P) - gi[MF + mu]
            F[j, i] = complex(int(re) * scale, int(im) * scale)
    return F


def floats(C, rho):
    """the fields of mode_second.py in float64 from the current Y"""
    Y = np.zeros((S.JF + 1, 2 * S.MF + 1), complex)
    scale = 2.0 ** -P
    for j in range(min(C.J, S.JF) + 1):
        for mu in range(-C.Mc, C.Mc + 1):
            Y[j, S.MF + mu] = complex(int(C.re[j][MF + mu]) * scale, int(C.im[j][MF + mu]) * scale)
    om = float(C.om) + (0.3 if mutate == "jac" else 0.0)
    S.kw["direct"] = "1"
    return S.fields(float(rho), om, Y)


def linearization(C, rho, Jb, Mb, tj):
    """the LU of [[-S0, dF/dw], [phase, 0]] on the block j <= Jb, odd |mu| <= Mb, S0 = A + C (d2)^-1 Q mode_second.py's block at lambda = 0"""
    F = floats(C, rho)
    om = F["om"]
    L, jr, mu = S.hill(S.lam_nu(F, Jb, 2 * Mb + 4), om, Jb, Mb)
    N = len(jr)
    d2 = -np.diag(L[N:, N:]).copy()
    M = np.zeros((N + 1, N + 1), complex)
    M[:N, :N] = -L[:N, :N] - (L[:N, N:] / d2[None, :]) @ L[N:, :N]
    del L
    # d/dw of (2j+1+i mu w) Y - c Z: Z_j = B(W) has 1/(2j+2+i mu w)
    mus = np.arange(-S.MF, S.MF + 1)
    jj = np.arange(S.JF + 1)[:, None]
    dZ = -1j * mus[None, :] / (2 * jj + 2 + 1j * mus[None, :] * om) * F["Z"]
    dG = S.mul2(F["c"], dZ)
    col = S.MF + np.arange(-Mb, Mb + 1, 2)
    y = F["Y"][:Jb + 1][:, col]
    M[:N, N] = (1j * np.arange(-Mb, Mb + 1, 2)[None, :] * y - dG[:Jb + 1][:, col]).ravel()
    w = (1j * np.arange(-Mb, Mb + 1, 2)[None, :] * y).ravel()
    M[N, :N] = w.conj() / np.linalg.norm(w)
    d = np.append(tj ** jr.astype(float), 1.0)                                                # h = t^j h': columns times t^j, rows over t^j
    M *= d[None, :]
    M /= d[:, None]
    return sl.lu_factor(M, overwrite_a=True, check_finite=False), d


def write(C, path, size, state, cut, Jb, Mb):
    """the center in mode_second.py's format, each part of a coefficient as two floats; returns omega's decimals"""
    rows = []
    for j in range(C.J + 1):
        for mu in range(-C.Mc, C.Mc + 1, 2):
            re, im = int(C.re[j][MF + mu]), int(C.im[j][MF + mu])
            rh, ih = re * 2.0 ** -P, im * 2.0 ** -P
            if abs(complex(rh, ih)) > 1e-40:
                rl, il = (re - int(D.fx(rh))) * 2.0 ** -P, (im - int(D.fx(ih))) * 2.0 ** -P
                rows.append([j, mu, rh, ih, rl, il])
    om_int = (C.om.numerator * 10 ** 40) // C.om.denominator
    om_str = f"{om_int // 10 ** 40}.{om_int % 10 ** 40:040d}"
    json.dump(dict(rho=str(C.rho), D="inf", omega=om_str, Eh=[], Y=rows, residual=size, state=state.replace("\\", "/").split("/")[-1], cut=cut,
                   block=[Jb, Mb], powers=C.J, harmonics=C.Mc), open(path, "w"))
    return om_str


def main():
    arg = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(arg) != 2 or "rho" not in kw:
        print(__doc__)
        return 2
    t0 = time.time()
    global MF
    rho = Fraction(kw["rho"])
    J, Mc = int(kw.get("J", 130)), int(kw.get("Mc", 121))
    MF = D.MF = min(int(kw.get("Mf", Mc + 30)), D.MF)                                              # the harmonics the field products keep
    Jb, Mb = int(kw.get("Jb", 90)), int(kw.get("Mb", 49))
    tj = float(kw.get("tj", 0.7))
    tol, its = float(kw.get("tol", 1e-20)), int(kw.get("its", 20))
    if arg[0].endswith((".json", ".part")):                                             # go on from a center of this program, or of the same format
        d = json.load(open(arg[0]))
        assert Fraction(d["rho"]) == rho
        om, cut = Fraction(d["omega"]), d.get("cut")
        U = [[[fmpz(0), fmpz(0)] for _ in range((Mc + 1) // 2)] for _ in range(J + 1)]
        for r in d["Y"]:
            if r[0] <= J and 0 < r[1] <= Mc:
                U[r[0]][r[1] // 2] = [D.fx(r[2]) + D.fx(r[4]), D.fx(r[3]) + D.fx(r[5])]
        say(f"center {arg[0]}: omega {float(om)!r}, rho {rho}")
    else:
        M, Jv, a, om, Yv = read_state(arg[0])
        cut = int(kw.get("cut", Jv))
        Yv = Yv[:cut + 1]
        say(f"state {arg[0]}: M {M} J {Jv} a {float(a)!r} omega {float(om)!r}; powers of v kept to {cut}")
        U, lost = to_u(Yv, a, rho, J)
        say(f"u-series to power {J} at rho {rho}: the sums of harmonic 1 lose at most {lost:.0f} digits")
    say("largest |Y_j| rho^j: " + " ".join(f"{j}:{max(abs(complex(int(r), int(i))) for r, i in U[j]) * 2.0 ** -P:.1e}" for j in range(0, J + 1, 10)))
    om += Fraction(kw.get("off", "0"))
    if mutate == "omega":
        om += Fraction(1, 10 ** 6)
    C = Field(rho, om, J, Mc)
    for j in range(J + 1):
        for i, (re, im) in enumerate(U[j]):
            if 2 * i + 1 <= Mc:
                C.put(j, 2 * i + 1, re, im)
    mus = np.arange(1, Mc + 1, 2)
    jj = np.arange(J + 1)[:, None]
    nb = len(range(1, Mb + 1, 2))
    window = int(kw.get("window", 12))
    keep = int(kw.get("keep", 0))
    nk = len(range(1, keep + 1, 2))
    lu = None
    size = float("inf")
    steps, changes, prev = [], [], None                                              # the steps taken and the changes of the correction
    for it in range(its + 1):
        t = time.time()
        F = residual(C)
        size = float(np.abs(F).max())
        inb = float(np.abs(F[:Jb + 1, :nb]).max())
        say(f"iterate {it}: largest |F| {size:.3e} (inside the block {inb:.1e}), omega {float(C.om)!r}, Y_(0,1) {int(C.re[0][MF + 1]) * 2.0 ** -P!r}  ({time.time() - t:.0f} s)")
        if keep:
            kept, size = float(np.abs(F[:, :nk]).max()), float(np.abs(F[:, nk:]).max())
            say(f"  kept harmonics (mu <= {keep}): largest |F| {kept:.3e}; above: {size:.3e}")
        if size < tol or it == its or not np.isfinite(size) or size > 1e6:
            break
        if keep:
            delta = -F / (2 * jj + 1 + 1j * mus[None, :] * float(C.om)); delta[:, :nk] = 0
            for j in range(J + 1):
                for i, mu in enumerate(range(1, Mc + 1, 2)):
                    if delta[j, i] != 0:
                        C.put(j, mu, C.re[j][MF + mu] + D.fx(float(delta[j, i].real)), C.im[j][MF + mu] + D.fx(float(delta[j, i].imag)))
            write(C, arg[1] + ".part", size, arg[0], cut, Jb, Mb)
            continue
        if lu is None:
            t = time.time()
            lu = linearization(C, rho, Jb, Mb, tj)
            say(f"  linearization on the block ({Jb}, {Mb}) formed and factored in {time.time() - t:.0f} s")
        full = np.concatenate([F[:Jb + 1, :nb][:, ::-1].conj(), F[:Jb + 1, :nb]], axis=1)      # mu = -Mb .. Mb
        lun, d = lu
        sol = d * sl.lu_solve(lun, np.concatenate([-full.ravel(), [0]]) / d, check_finite=False)
        h = sol[:-1].reshape(Jb + 1, 2 * nb)
        h = (h[:, nb:] + h[:, :nb][:, ::-1].conj()) / 2                                           # the real part of the field, mu > 0
        delta = -F / (2 * jj + 1 + 1j * mus[None, :] * float(C.om))                               # outside the block: the diagonal
        delta[:Jb + 1, :nb] = h
        f = np.append(delta.ravel(), float(sol[-1].real) if mutate != "omega" else 0.0)           # the correction: the chord step
        if prev is not None:
            changes.append(f - prev)
        steps, changes = steps[-window:], changes[-window:]
        step = f
        if changes and mutate != "jac":                                                          # Anderson mixing over the last steps
            DF, DX = np.array(changes).T, np.array(steps[-len(changes):]).T
            scale = np.linalg.norm(DF, axis=0)
            re_im = lambda v: np.concatenate([v.real, v.imag])                                     # the field is real: the step is linear over the reals only
            gamma = np.linalg.lstsq(re_im(DF / scale), re_im(f), rcond=1e-12)[0] / scale
            step = f - (DX + DF) @ gamma
        prev = f
        steps.append(step)
        delta, dw = step[:-1].reshape(F.shape), float(step[-1].real)
        for j in range(J + 1):
            for i, mu in enumerate(range(1, Mc + 1, 2)):
                d_ = delta[j, i]
                if d_ != 0:
                    C.put(j, mu, C.re[j][MF + mu] + D.fx(float(d_.real)), C.im[j][MF + mu] + D.fx(float(d_.imag)))
        C.set_omega(C.om + Fraction(dw))
        write(C, arg[1] + ".part", size, arg[0], cut, Jb, Mb)
    ok = size < tol
    om_str = write(C, arg[1], size, arg[0], cut, Jb, Mb)
    Delta = 2 * np.pi / float(C.om)
    big = [max(abs(complex(int(C.re[j][MF + mu]), int(C.im[j][MF + mu]))) for mu in range(1, Mc + 1, 2)) * 2.0 ** -P for j in range(J + 1)]
    say(f"Delta {Delta:.15f}  omega {om_str[:36]}  |Y_(0,1)| {abs(int(C.re[0][MF + 1])) * 2.0 ** -P:.15f}")
    say("largest |Y_j| rho^j: " + " ".join(f"{j}:{big[j]:.1e}" for j in range(0, J + 1, 10)))
    for m in (21, 41, 49, 51, 61, 81, 101, Mc):
        if m <= Mc:
            say(f"  harmonic {m}: largest |Y_(j,{m})| rho^j {max(abs(complex(int(C.re[j][MF + m]), int(C.im[j][MF + m]))) for j in range(J + 1)) * 2.0 ** -P:.1e}")
    say(("PASS" if ok else "FAIL") + f" largest |F| {size:.3e} (tol {tol:.0e}){' (mutation ' + mutate + ')' if mutate else ''}; total {time.time() - t0:.0f} s")
    return 0 if ok else 1


if __name__ == "__main__":
    assert ONE == fmpz(1) << P and JN >= 1
    sys.exit(main())
