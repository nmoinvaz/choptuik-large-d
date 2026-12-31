#!/usr/bin/env python3
"""mode_rule.py: why solution k has k - 1 pairs of growing modes at D = infinity (#1326); notes/MODE_COUNT_RULE.md.

    mode_rule.py family STATE --solution=K [--J=80 --M=19 --s=0,0.1,...,1 --out=CSV --mutate=drop|const]
                                                        every rate L with growth above --floor (default -0.5) of the test field on the state with
                                                        c_s = c0 + s (c - c0), c0 the echo mean of c (solver/inner_conv/mode_field.py, dense eigenvalues)

L is the growth rate at D = infinity, lam = L - 2 (mode_field.py's eigenvalue), lam' = lam + i omega the rate in a tone's frame.  Rates are taken mod
2 i omega with Im lam in (-omega, omega].  A rate is kept when two blocks (J, M) and (J - 10, M - 4) agree to --tol (default 5e-3).
c0(u) = sqrt(G(theta0 + beta u)/G(theta0)) is the closed form of mode_tones.py leading.  Numerical evidence.  One BLAS thread per process.
"""
import csv
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "inner_conv"))
import mode_field as MF  # noqa: E402

KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate", "")


def say(t):
    print(t, flush=True)


class Family(MF.State):
    """mode_field.State with c replaced by c0 + s (c - c0); c0 is the part of c with harmonic 0 (the diagonal of each product matrix)"""

    def __init__(f, path, J, M, s, const=False):
        super().__init__(path, J, M)
        c = f.c[:J + 1]
        diag = np.eye(f.n) * np.einsum("kii->k", c)[:, None, None] / f.n
        if const:
            diag = np.zeros_like(c)
            diag[0] = np.eye(f.n)
        f.c[:J + 1] = diag + (0 if const else s) * (c - diag)
        f.d = np.zeros_like(f.c)
        f.d[0] = np.eye(f.n)
        for k in range(1, J + 1):
            f.d[k] = -np.sum(f.c[1:k + 1] @ f.d[k - 1::-1], axis=0)


def reduce_mod(z, w):
    """lam with Im in (-w, w]; lam within 1e-4 of Im = -w goes to Im = +w"""
    im = (z.imag + w) % (2 * w) - w
    if im < -w + 1e-4:
        im += 2 * w
    return complex(z.real, im)


def block_rates(path, J, M, s, line, const):
    S = Family(path, J, M, s, const)
    ev = np.linalg.eigvals(S.dense(float(KW.get("tj", 0.7))))
    w = S.omega
    return [z for z in ev if z.real > line - 0.05 and abs(z.imag) <= w + 1e-3], w, S.sha


def converged(path, J, M, s, line, const, tol):
    """rates of the block (J, M) that the block (J - 10, M - 4) has too, mod 2 i omega, one of each"""
    big, w, sha = block_rates(path, J, M, s, line, const)
    small, _, _ = block_rates(path, J - 10, M - 4, s, line - 0.1, const)
    small = [reduce_mod(z, w) for z in small]
    out = []
    for z in sorted(big, key=lambda z: (-z.real, abs(z.imag))):
        if z.real <= line:
            continue
        r = reduce_mod(z, w)
        move = min((abs(r - v) for v in small), default=np.inf)
        if move < tol and not any(abs(r - v) < 1e-5 for v, _ in out):
            out.append((r, move))
    return out, w, sha


def family(path):
    k = int(KW["solution"])
    J, M = int(KW.get("J", 80)), int(KW.get("M", 19))
    svals = [float(x) for x in KW.get("s", ",".join(f"{i / 10:g}" for i in range(11))).split(",")]
    floor, tol = float(KW.get("floor", -0.5)), float(KW.get("tol", 5e-3))
    rows = []
    for s in svals:
        t = time.time()
        out, w, sha = converged(path, J, M, s, floor - 2, MUT == "const", tol)
        if MUT == "drop" and abs(s - 0.5) < 1e-9:
            growing = [i for i, (z, _) in enumerate(out) if z.real > -2 + 1e-3 and z.imag > 1e-3]
            del out[growing[len(growing) // 2]]
        for z, move in out:
            rows.append(dict(solution=k, s=s, growth=z.real + 2, im=z.imag, change=move, omega=w, J=J, M=M, sha=sha[:16]))
        up = [z for z, _ in out if z.real > -2 + 1e-3]
        say(f"solution {k} s {s:g}: {len(out)} rates above growth {floor:g}, {len(up)} with growth above 0; {time.time() - t:.0f} s")
    if KW.get("out"):
        with open(KW["out"], "w", newline="\n") as f:
            keys = list(rows[0])
            f.write(",".join(keys) + "\n")
            for r in rows:
                f.write(",".join(f"{r[x]:.9f}" if isinstance(r[x], float) else str(r[x]) for x in keys) + "\n")
    return 0


LAW = os.path.join(HERE, "..", "inner_conv", "data", "ladder_law_states.csv")


def lead_params(k):
    """omega, theta0 = atanh(shape number), beta = omega^2 G(theta0)/2, u_s = theta0/beta of the closed-form c0 (mode_tones.py leading)"""
    from flint import acb, arb
    row = next(r for r in csv.DictReader(open(LAW)) if int(r["solution"]) == k)
    w, th0 = arb(row["omega"]), arb(row["k"]).atanh()
    m = acb(-2 * th0).exp()
    g0 = (4 / (arb.pi() ** 2) * (1 - m) * m.elliptic_k() * m.elliptic_k()).real
    beta = w * w * g0 / 2
    return w, th0, beta, th0 / beta


def c_series(k, N, shift=None):
    """Taylor coefficients c_0..c_N of c0(u) = sqrt(G(theta0 + beta u)/G(theta0)); G(theta) = s^2/agm(1, s)^2, s^2 = 1 - e^(-2 theta).
    shift (a fraction) moves the branch point u = -u_s by that fraction of u_s, keeping c0(0) = 1: a control"""
    from flint import arb, arb_series, ctx
    w, th0, beta, us = lead_params(k)
    ctx.cap = N + 1
    if shift:
        th0 = th0 * (1 + arb(str(shift)))
    u = arb_series([0, 1])
    s = (1 - (-2 * (th0 + beta * u)).exp()).sqrt()
    a, b = arb_series([1]), s
    for _ in range(int(np.log2(ctx.prec)) + 6):
        a, b = (a + b) / 2, (a * b).sqrt()
    h = s / a
    c = h.coeffs()
    return [x / c[0] for x in c] + [arb(0)] * (N + 1 - len(c))


def stokes(lam, c, N, M=None, tail=False):
    """S(lam') = lim a_n / (2^n Gamma(n + lam' - 1/2 - c_1)), the Stokes multiplier of the formal series chi = sum a_n u^n of the averaged equation
    (lam' + 2 u d/du) chi = c Q, (lam' + 1 + 2 u d/du) Q = 2 c dchi/du.  The late a_n are matched to the series d_m of the other solution
    e^(-1/(2u)) u^(1/2 + c_1 - lam') sum d_m u^m: a_n = S 2^n sum_m d_m 2^-m Gamma(n + g - m), g = lam' - 1/2 - c_1; M terms, cut at the smallest one.
    Returns S and the relative size of the first left-out term"""
    from flint import acb
    x = [acb(1)]
    q = []
    for n in range(N):
        qn = (lam + 2 * n) * x[n]
        for j in range(1, n + 1):
            qn -= c[j] * q[n - j]
        q.append(qn)
        t = (lam + 1 + 2 * n) * qn / 2
        for j in range(1, n + 1):
            t -= c[j] * (n - j + 1) * x[n - j + 1]
        x.append(t / (n + 1))
    c1 = c[1]
    g = lam - acb(1) / 2 - c1
    M = M or min(N // 3, 80)
    d, y = [acb(1)], [acb(1)]
    two_rho = 1 + 2 * c1 - 2 * lam
    for n in range(1, M + 1):
        R = (lam + two_rho + 2 * n - 2) * d[n - 1]
        for j in range(1, n + 1):
            R -= c[j] * y[n - j]
        rhs = -c1 * (two_rho + 2 * n - 2) * d[n - 1]
        for j in range(2, n + 2):
            rhs -= c[j] * y[n + 1 - j]
            rhs -= c[j] * d[n + 1 - j]
            if n - j >= 0:
                rhs -= c[j] * (two_rho + 2 * n - 2 * j) * d[n - j]
        dn = -(rhs - (lam - c1 - 2 * n) * R) / (2 * n)
        d.append(dn)
        y.append(dn + R)
    terms = [d[m] / acb(2) ** m * (N + g - m).gamma() for m in range(M + 1)]
    size = [float(abs(t / terms[0]).mid()) for t in terms]
    best = min(range(min(4, M), M + 1), key=lambda m: size[m])
    total = sum(terms[:best], acb(0))
    S = x[N] / (acb(2) ** N * total)
    return (S, size[best], x, d) if tail else (S, size[best])


def main():
    cmd = ARGS[0] if ARGS else ""
    if cmd == "family":
        sys.exit(family(ARGS[1]))
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
