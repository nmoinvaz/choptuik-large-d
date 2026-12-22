#!/usr/bin/env python3
"""capd_flow's vector field against an independent evaluation at random points (not rigorous; numbers, not intervals).

    python3 field_check.py [--M=1,3,5,7] [--points=4] [--kv=K] [--kc=K] [--mutate=sign|eps:2.000000000001]

The independent side evaluates the inner equations as proof/A_certify.md section 2 writes them, in xi, D, S, C:
    L D = C S,  L S = C xi dD/dxi + C (D^2/2 - 1) D,  xi dC/dxi = C D^2/2,  L = xi^2 d/dxi + w xi d/dtheta,
with every product formed on a grid of 64 angles and projected by a discrete Fourier sum onto its result's harmonics
(odd |mu| <= M, even |nu| <= M + 1). It is then carried to the integrator's variables by the chain rule. capd_flow has
the (P, V, C) equations of proof/A_lemmas_M.md section 1 as sums over pairs of harmonics in the variable log u. The two
share no code. Exit 0 if every component at every point agrees to 1e-30 relative to the point's largest component, 3
otherwise.
"""
import os
import random
import subprocess
import sys
import tempfile

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("CAPD_FLOW", os.path.join(HERE, "build", "capd_flow"))
GRID, BAR = 64, 1e-30


def harmonics(M):
    return list(range(-M, M + 1, 2)), list(range(-M - 1, M + 2, 2))


def on_grid(c):
    return [mp.fsum(v * mp.expjpi(mp.mpf(2 * h * j) / GRID) for h, v in c.items()) for j in range(GRID)]


def project(f, hs):
    return {h: mp.fsum(f[j] * mp.expjpi(-mp.mpf(2 * h * j) / GRID) for j in range(GRID)) / GRID for h in hs}


def product(a, b, hs):
    return project([x * y for x, y in zip(on_grid(a), on_grid(b))], hs)


def rhs(M, u, w, P, V, c):
    """d(P, V, c)/d log u at u = 1/xi^2"""
    odd, even = harmonics(M)
    xi = 1 / mp.sqrt(u)
    z = xi * xi
    sm = {m: 1j * m * w for m in odd}
    Q = {m: V[m] + (1 + sm[m]) * P[m] for m in odd}
    D = {m: xi * P[m] for m in odd}
    S = {m: z * Q[m] for m in odd}
    C = {n: c[n] + (1 if n == 0 else 0) for n in even}
    CS = product(C, S, odd)
    xD = {m: (CS[m] - sm[m] * xi * D[m]) / xi for m in odd}              # xi dD/dxi
    E = {n: v / 2 for n, v in product(D, D, even).items()}
    CE = product(C, E, even)
    a, b, d = product(C, xD, odd), product(CE, D, odd), product(C, D, odd)
    xS = {m: (a[m] + b[m] - d[m] - sm[m] * xi * S[m]) / xi for m in odd}
    dP = {m: -(xD[m] / xi - P[m]) / 2 for m in odd}                      # xi d/dxi = -2 d/d log u
    dQ = {m: -(xS[m] / z - 2 * Q[m]) / 2 for m in odd}
    dV = {m: dQ[m] - (1 + sm[m]) * dP[m] for m in odd}
    return dP, dV, {n: -CE[n] / 2 for n in even}


def main():
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    Ms = [int(v) for v in opt.get("M", "1,3,5,7").split(",")]
    npts = int(opt.get("points", "4"))
    mp.mp.dps = 60
    rng = random.Random(360)

    def dec():
        return repr(rng.randint(-10 ** 30, 10 ** 30)) + "e-30"
    ok = True
    for M in Ms:
        odd, even = harmonics(M)
        nc = len(odd) * 2 + len(even)
        lines, pts = ["phi 5 8"], []
        phi = mp.pi * 5 / 8
        for i in range(npts):
            ray = i % 2 == 0
            s = mp.mpf(rng.randint(1, 1023)) / 1024
            y = [dec() for _ in range(2 * nc)] + [repr(rng.randint(3 * 10 ** 30, 4 * 10 ** 30)) + "e-30"]
            if ray:
                lines.append(f"point ray 336.5 44.25 {mp.nstr(s, 20)}")
                r = mp.mpf("336.5") + (mp.mpf("44.25") - mp.mpf("336.5")) * s
                u, dtau = r * mp.expj(-phi), (mp.mpf("44.25") - mp.mpf("336.5")) / r
            else:
                lines.append(f"point arc 44.25 0 {mp.nstr(s, 20)}")
                u, dtau = mp.mpf("44.25") * mp.expj(-phi * (1 - s)), 1j * phi
            lines += [f"v {k} {v}" for k, v in enumerate(y)]
            pts.append((u, dtau, [mp.mpf(v) for v in y]))
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
            fh.write("\n".join(lines) + "\n")
        cmd = [BIN, str(M), "field", fh.name, "--prec=200"]
        cmd += [f"--{k}={opt[k]}" for k in ("mutate", "kv", "kc") if k in opt]
        out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
        os.unlink(fh.name)
        got = {}
        for ln in out.splitlines():
            _, n, i, lo, hi = ln.split()
            got[int(n), int(i)] = (mp.mpf(lo) + mp.mpf(hi)) / 2
        worst = mp.mpf(0)
        for n, (u, dtau, y) in enumerate(pts):
            z = [mp.mpc(y[2 * k], y[2 * k + 1]) for k in range(nc)]
            no = len(odd)
            P, V, c = dict(zip(odd, z[:no])), dict(zip(odd, z[no:2 * no])), dict(zip(even, z[2 * no:]))
            dP, dV, dc = rhs(M, u, y[-1], P, V, c)
            ref = [dtau * v for v in list(dP.values()) + list(dV.values()) + list(dc.values())]
            size = max(abs(v) for v in ref)
            for k, v in enumerate(ref):
                worst = max(worst, abs(mp.mpc(got[n, 2 * k], got[n, 2 * k + 1]) - v) / size)
            worst = max(worst, abs(got[n, 2 * nc]))
        good = worst < BAR
        ok = ok and good
        print(f"M = {M}: {npts} random points, {2 * nc + 1} components: largest relative difference "
              f"{mp.nstr(worst, 3)} ({'agree' if good else 'DIFFER'})")
    print(f"FIELD CHECK{' [mutation ' + opt['mutate'] + ']' if 'mutate' in opt else ''}: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
