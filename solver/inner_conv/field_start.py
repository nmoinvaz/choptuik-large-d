#!/usr/bin/env python3
"""field_start.py STATE.npz A M:J[,M:J...] [--L=4] [--x=1.02] [--W=...] [--show=1] [--out=FILE.npz]: solve conv_v.py's system from a full solve's
fields (a form S state). Its few nodes with x < --x give p, m and c at M times each. The start fits y/xi and sigma/u there by the powers up to v^L,
v = u/(u + A). Gauss-Newton then weighs the equations against the data, whose weight falls along --W; the last solves use the equations alone.
Runs with hp/ on the path."""
import sys
import time

import mpmath as mp
import numpy as np

from conv_v import ConvV, newton
from octo_corrector import load_o


def fields(path):
    z8, meta = load_o(path); M, nodes = int(meta["M"]), [float(x) for x in meta["nodes"]]; n = float(mp.mpf(meta["D_str"]) - 2)
    v = np.array([float(mp.fsum(mp.mpf(float(q[i])) for q in z8)) for i in range(len(z8[0]))]); w = 2 * np.pi / v[-1]; th = np.pi * np.arange(M) / M
    k = np.arange(-M + 2, M, 2); ck = np.exp(-1j * np.outer(k, th)) @ v[M:2 * M] / M; gk = ck / (1 - 1j * k * w); g = np.real(np.exp(1j * np.outer(th, k)) @ gk); lam = w * np.log(g)
    b = [2 * M + 3 * M * i for i in range(len(nodes))]; p, m = np.array([v[i:i + M] for i in b]), np.array([v[i + M:i + 2 * M] for i in b]); x = np.array(nodes)
    return n, w, x, (x[:, None] / g / np.sqrt(n)) ** 2, np.broadcast_to(th - lam, p.shape), p - m, np.sqrt(n) * (p + m), v[-1]


def main():
    a = [q for q in sys.argv[1:] if not q.startswith("--")]; kw = dict(q[2:].split("=", 1) for q in sys.argv[1:] if q.startswith("--")); A = float(a[1])
    n, w, x, u, th, y, s, Delta = fields(a[0]); keep = x < float(kw.get("x", 1.02)); u, th, y, s = (q[keep].ravel() for q in (u, th, y, s)); v = u / (u + A); t = None; fy, fs = y / np.sqrt(u), s / u
    for M, J in ((int(p), int(q)) for p, q in (z.split(":") for z in a[2].split(","))):
        t0 = time.time(); K = (M + 1) // 2; q = ConvV(M, J, A, 1 / n)
        if t is None:
            for turn in range(3):                                          # the phase in which Y_(0,1) is -i times its size, from the fit
                size = (J + 1, K); no = np.zeros(size, complex); N = len(q.pack(no, no, 0.0)); V = v[:, None] ** np.arange(J + 1); E = np.exp(1j * np.outer(th, 2 * np.arange(K) + 1)); B = np.zeros((2 * len(v), N))
                G = (V[:, :, None] * E[:, None, :]).reshape(len(v), -1); at = np.arange(1, G.shape[1] + 1).reshape(size) + 0j
                for part, (P, Z, off) in enumerate(((at, no, 0), (no, at, len(v)))):
                    for f, c in ((1, 2 * G.real), (1j, -2 * G.imag)):
                        pos = np.rint(q.pack(P * f, Z * f, 0.0)).astype(int)[:N]; hit = np.nonzero(pos)[0]; B[off:off + len(v), hit] = c[:, pos[hit] - 1]
                data = np.concatenate([fy, fs]); wt = np.concatenate([np.full(len(v), 1 / abs(fy).max()), np.full(len(v), 1 / abs(fs).max())]); B, data = B * wt[:, None], data * wt; z = np.zeros(N); z[-1] = w
                low = np.zeros((J + 1, K)); low[:int(kw.get("L", 4)) + 1] = 1; use = np.nonzero(q.pack(low * (1 + 1j), low * (1 + 1j), 0.0))[0]; z[use] = np.linalg.lstsq(B[:, use], data, rcond=1e-12)[0]
                f1 = z[0] + 1j * z[1]; th = th + np.angle(f1 / abs(f1) * 1j)
            print(f"nodes {keep.sum()} up to v {v.max():.2f}; the first fit misses by {abs(B @ z - data).max():.1e}, |R| {np.linalg.norm(q.res(z)):.1e}", flush=True)
            for W in [float(k) for k in kw.get("W", "1000,1000,1000,1000,100,100,100,10,10,10,1,1,1,0.1,0.1").split(",")]:
                R, Jm = q.res(z, True); H = np.concatenate([Jm, W * B]); r = np.concatenate([R, W * (B @ z - data)]); Qh, Rh = np.linalg.qr(H); d = np.linalg.solve(Rh, -(Qh.T @ r)); lam = 1.0; F = np.linalg.norm(r)
                while lam > 1e-3 and np.linalg.norm(np.concatenate([q.res(z + lam * d), W * (B @ (z + lam * d) - data)])) > F: lam /= 2
                z = z + lam * d
                if "show" in kw: print(f"   weight {W:g}: |R| {np.linalg.norm(q.res(z)):.1e}, data missed by {abs(B @ z - data).max():.1e}, damping {lam:.2g}, Delta {2 * np.pi / z[-1]:.8f}", flush=True)
        else: z = q.lift(t, z)
        r0 = np.linalg.norm(q.res(z)); z, r, st = newton(q, z, it=25); t = q; h = q.report(z)
        print(f"M {M} J {J} a {A:.4f}: |R| {r0:.1e} -> {r:.1e}, step {st:.0e}, Delta {h['Delta']:.10f}  A {h['A']:.7f}  minus the full solve {h['Delta'] - Delta:+.1e}  radius {h['radius']:.3f} tails {h['tail_j']:.0e} {h['tail_mu']:.0e}  {time.time() - t0:.0f} s", flush=True)
        if "out" in kw: np.savez(kw["out"], M=M, J=J, a=A, e=1 / n, x=z)              # also when not converged: conv_vmp.py goes on from it
        if r > 1e-7: sys.exit(1)


if __name__ == "__main__": main()
