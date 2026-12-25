"""The small singular values of rtshoot's Jacobian at solved states, where their vectors live, and how curved the system is
along them, which sets the size of Newton's basin.

    python3 solver/rt/rt_shoot_svd.py RTSHOOT STATE.rts ... [--k=6] [--eps=1e-4]

RTSHOOT is the binary of solver/rt/shoot, whose command `jac STATE OUT` gives the Jacobian in f64. For each state: the
largest and the smallest singular values; for the smallest ones the shares of the right vector (unknowns) and of the
left one (rows) by block, by field and by harmonic of t; and the curvature kappa(v) = |J^-1 (J(z + eps v) - J(z)) v| /
eps for the unit vector v. For a start z* + r v the first Newton step leaves about kappa r^2 / 2, so r must stay below
about 2 / kappa: the basin along v. The same is printed for random smooth unknowns as a comparison.
"""
import os
import subprocess
import sys
import tempfile
import numpy as np
import scipy.linalg as sl

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt_shoot import read, write

FIELDS = ("w1", "s2", "d2", "s3", "d3", "s4", "d4")


def jac(exe, h, z, opts):
    with tempfile.TemporaryDirectory() as d:
        write(d + "/s.rts", h["D"], h["M"], h["nodes"], list(z))
        subprocess.run([exe, "jac", d + "/s.rts", d + "/j.bin"] + opts, check=True, stdout=subprocess.DEVNULL)
        b = open(d + "/j.bin", "rb").read()
    n = int.from_bytes(b[:8], "little")
    return np.frombuffer(b, "<f8", offset=8).reshape(n, n).T


def rows(K, unknowns):
    """(block, field) of each run of M entries."""
    if unknowns:
        return ([("centre", f) for f in ("d2", "d3", "d4")] + [(f"node {i}", f) for i in range(K) for f in FIELDS]
                + [("cone", f) for f in ("p2", "m2", "m3", "m4")])
    return [(f"block {b}", f) for b in range(K + 1) for f in FIELDS]


def shares(v, M, lab):
    f = v[:M * len(lab)].reshape(len(lab), M)
    e = (f ** 2).sum(axis=1)
    out = {}
    for (b, q), x in zip(lab, e):
        out.setdefault("block", {}).setdefault(b, 0)
        out["block"][b] += x
        out.setdefault("field", {}).setdefault(q, 0)
        out["field"][q] += x
    ph = np.exp(-1j * np.pi * np.arange(M) / M)
    k = np.fft.fftfreq(M, 1 / M)
    H = {}
    for (b, q), r in zip(lab, f):
        odd = q in ("s4", "d4", "m4")
        G = np.abs(np.fft.fft(r * (ph if odd else 1))) ** 2 / M
        for kk, g in zip(np.abs(k + 0.5) if odd else np.abs(k), G):
            H[kk] = H.get(kk, 0) + g
    out["harmonic"] = H
    top = lambda d, m: " ".join(f"{a if isinstance(a, str) else f'{a:g}'}:{x:.0%}" for a, x in sorted(d.items(), key=lambda t: -t[1])[:m])
    hi = sum(x for a, x in H.items() if a > M / 4)
    return f"{top(out['block'], 4)} | {top(out['field'], 4)} | {top(H, 5)}; above {M // 4}: {hi:.1e}; rest (mu or phase) {1 - e.sum():.0e}"


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    if len(pos) < 2:
        sys.exit(__doc__)
    nk, eps = int(kw.get("k", 6)), float(kw.get("eps", 1e-4))
    for p in pos[1:]:
        h, z = read(p)
        M, K = h["M"], len(h["nodes"])
        zz = np.zeros((2, z.shape[1]))
        zz[:min(2, len(z))] = z[:2]
        J = jac(pos[0], h, zz, [])
        U, s, Vt = sl.svd(J)
        lu = sl.lu_factor(J)
        print(f"{os.path.basename(p)}: D {h['D']} M {M} n {len(s)}; singular values {s[0]:.2e} .. " + " ".join(f"{v:.2e}" for v in s[-8:]))
        dz = lambda v: (zz[0] + eps * v, zz[1])

        def kappa(v):
            return np.linalg.norm(sl.lu_solve(lu, (jac(pos[0], h, dz(v), []) - J) @ v)) / eps
        for j in range(1, nk + 1):
            v, u = Vt[-j], U[:, -j]
            c = kappa(v)
            print(f"  sigma {s[-j]:.3e}  kappa {c:.2e}  basin 2/kappa {2 / c:.1e}")
            print(f"     unknowns: {shares(v, M, rows(K, True))}")
            print(f"     rows:     {shares(u, M, rows(K, False))}", flush=True)
        rng = np.random.default_rng(1)
        t = 2 * np.pi * np.arange(M) / M
        for r in range(3):
            v = np.concatenate([sum(rng.normal() / (1 + k) ** 2 * np.cos((k + (q in ("s4", "d4", "m4")) / 2) * t + rng.uniform(0, 6.3))
                                    for k in range(6)) for _, q in rows(K, True)] + [[rng.normal()]])
            v /= np.linalg.norm(v)
            c = kappa(v)
            print(f"  random smooth unit vector: kappa {c:.2e}  basin 2/kappa {2 / c:.1e}; |J^-1 v| {np.linalg.norm(sl.lu_solve(lu, v)):.1e}", flush=True)


if __name__ == "__main__":
    main()
