#!/usr/bin/env python3
"""far_box_fft.py: the section's convolution products by a 2-D FFT, with a bound of their rounding (#89, proof/A_far_box.md section 2).

    far_box_fft.py estimate --fields=F.pkl [--N1=140 --Lm=216 --M2=158 --J=90 --J0=90 --P=288 --Q=600 --mit=12 --mu=2 --out=OUT.json]
        the size of the rounding bound at the sizes of a case, from the fields alone (no section is built): what it adds to a and b_N through a_dag

The convolution of the section, out[d, a] = sum_{l <= d, b} f[l][a - b] x[d - l, b] (nk_point.Matrices.mul), is done as ifft2(fft2(f) * fft2(x)) on a grid of P powers and Q harmonics that
is large enough for no wrap-around into the rows that are kept (`grid`). What the rounding of that costs is normwise, not entrywise (note section 2): Lemma F.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
_argv = sys.argv; sys.argv = sys.argv[:1]
import far_weighted_block as fb  # noqa: E402
sys.argv = _argv

U = fb.U


def gam(n, u=U):
    return n * u / (1 - n * u)


def fft_eps(P, Q, mu_u=2.0, u=U):
    """eps of the 2-D transform, relative to the 2-norm of its result: theta_P + theta_Q + theta_P theta_Q, theta_N = L eta/(1 - L eta), L = log2 N, eta = mu + gamma_4 (sqrt 2 + mu),
    mu = mu_u u the error of the twiddle factors (Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., Theorem 24.2 for the radix-2 transform (unverified: stated from
    memory, the book was not read); numpy's transform of these sizes is assumed to obey it, section 2)"""
    mu = mu_u * u; eta = mu + gam(4, u) * (np.sqrt(2.0) + mu)
    th = lambda N: (lambda x: x / (1 - x))(np.log2(N) * eta)
    return th(P) + th(Q) + th(P) * th(Q)


def conv_error(Phi, f2, N, eps, u=U, exact_kernel=False):
    """bound factor of the rounding of one FFT convolution with the kernel of max |fft| Phi (before its own error) and 2-norm f2, on N = P Q points, times the 2-norm of its input:
    the input's transform eps, the kernel's transform error eps sqrt(N) f2 (as a bound of every entry), the products (sqrt 2 gamma_2 relative) and the inverse transform"""
    kap = np.sqrt(2.0) * gam(2, u) * 1.01; d = u * Phi * 1.01 if exact_kernel else eps * np.sqrt(N) * f2; Ph = Phi + d
    return (eps * Phi + d + eps * d + kap * Ph * (1 + eps) + eps * Ph * (1 + kap) * (1 + eps)) * (1 + u) * 1.01


def grid(nX, nF, hX, hF, hOut):
    """smallest P, Q of the form 2^a 3^b 5^c that avoid wrap-around: linear support of x * f against the kept window. Powers: x in [0, nX), f in [0, nF), kept [0, nX);
    harmonics: x in [-hX, hX], f in [-hF, hF], kept [-hOut, hOut]"""
    ok = lambda n: all(n % p == 0 or True for p in (2,))
    def fast(m):
        while True:
            k = m
            for p in (2, 3, 5):
                while k % p == 0: k //= p
            if k == 1: return m
            m += 1
    return fast(nX + nF - 1), fast(max(hX + hF + hOut + 1, hOut + hX + hF + 1))


def fields_norms(fl, N1, P, Q, names=("W", "Z1", "R1", "G", "c")):
    out = {}
    for k in names:
        A = fl.arr[k][:N1 + 1]; F = np.fft.fft2(A, s=(P, Q), axes=(0, 1))
        out[k] = dict(l1=float(np.abs(A).sum()), l2=float(np.sqrt((np.abs(A) ** 2).sum())), Phi=float(np.abs(F).max()))
    return out


def estimate():
    fl = fb.load_fields(KW["fields"]); N1 = int(KW.get("N1", 140)); Lm = int(KW.get("Lm", 216)); M2 = int(KW.get("M2", 158)); J = int(KW.get("J", 90)); J0 = float(KW.get("J0", 90))
    mit = int(KW.get("mit", 12)); mu_u = float(KW.get("mu", 2.0)); L = fl.L; n = N1 + 1
    P0, Q0 = grid(n, n, Lm + 1, L, Lm); P = int(KW.get("P", P0)); Q = int(KW.get("Q", Q0)); N = P * Q; eps = fft_eps(P, Q, mu_u)
    nm = fields_norms(fl, N1, P, Q); w = float(fl.omega); e = float(fl.e); r = float(fl.r); e1 = e / (1 - e)
    j = np.arange(N1 + 2)[:, None]; o = np.arange(-Lm, Lm + 1)[(np.arange(-Lm, Lm + 1)) % 2 != 0]
    bmax = float(np.abs(2 * (j + 1) / (2 * j + 2 + 1j * o[None] * w) / r).max()); amax = float(np.abs((1 + e * (2 * j + 1)) / (2 * j + 1 + 1j * o[None] * w)).max()); hmax = 1.0
    iota = r / 2; g_e = 8 * U * 1.01
    ek_ = KW.get("kernel", "exact") == "exact"; ce = {k: conv_error(v["Phi"], v["l2"], N, eps, exact_kernel=ek_) for k, v in nm.items()}
    Y1 = float(np.sqrt((np.abs(fl.arr["Y1"][:N1 + 2]) ** 2).sum())); c2 = nm["c"]["l2"]; sY = Y1; sZ = bmax * c2
    z1, r1, w1, g1, c1 = (nm[k]["l1"] for k in ("Z1", "R1", "W", "G", "c"))
    q2 = hmax * (z1 * bmax * w1 * iota + r1); D = hmax * (sY + z1 * sZ) / (1 - q2); kn = iota * D; dZn = sZ + bmax * w1 * kn
    ed = 0.0
    for _ in range(mit):
        loc = hmax * (z1 * bmax * ce["W"] * kn + ce["Z1"] * dZn + ce["R1"] * D + g_e * (D + dZn + kn) * 3)
        ed = hmax * (z1 * bmax * w1 * iota + r1) * ed + loc
    ek = iota * ed; edz = bmax * (w1 * ek + ce["W"] * kn)
    eP = amax * (g1 * ek + ce["G"] * kn + c1 * edz + ce["c"] * dZn + g_e * (kn + dZn) * 3)
    wf = fb.fwh.wfun("H", 2.0, J0); wBmax = float(wf(N1, Lm))
    mi = np.arange(1, M2 + 1, 2); jj, mm = np.repeat(np.arange(J + 2), len(mi)), np.tile(mi, J + 2); wc = wf(jj, mm); S = float(np.sqrt((1.0 / wc ** 2).sum()))
    err_w = wBmax * eP * S
    out = dict(N1=N1, Lm=Lm, M2=M2, J=J, P=P, Q=Q, eps=eps, mu_u=mu_u, mit=mit, norms=nm, conv_err_factor=ce, bmax=bmax, amax=amax, q2=q2, D=D, sY=sY, sZ=sZ, kn=kn, dZn=dZn, e_d=ed, e_P_col=eP,
               wBmax=wBmax, sum_inv_wc=S, err_weighted=err_w, a_dag=8.9002e7, adds=err_w * 8.9002e7)
    print(json.dumps(out, indent=1, default=float))
    if "out" in KW: json.dump(out, open(KW["out"], "w"), indent=1, default=float)
    return 0


def main():
    cmd = POS[0] if POS else ""
    if cmd == "estimate": return estimate()
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main())
