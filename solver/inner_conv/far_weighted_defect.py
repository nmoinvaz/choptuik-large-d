#!/usr/bin/env python3
"""far_weighted_defect.py: the center's defect after the approximate inverse, X'F, at D = 100 in the weighted norm (#89, proof/A_far_d100.md), and a refinement of the center.

Lemma 2 of proof/A_all.md needs R >= ||X'F(x0)||, where X' inverts the block (powers <= J, harmonics <= M, and omega) and is 1 elsewhere, and closes when
R < (1 - Z)^2 / (2 C). In Lemma E's norm max(||x_B||, lambda ||x_F||_w) a vector has ||x||_w^2 <= (1 + 1/lambda^2) times its square, so C = a_dag K Z2~ (1 + 1/lambda^2)
and R = max(||X'P F||, lambda ||(1 - P)F||_w). F = A_e(c Z) - Y comes from the fields' fixed point arrays in 200 bits, X' from the float64 section: *numerical evidence*, no bound.
In the norm ||Y||_w + |omega| the constants a, b and a_dag are at most sqrt(2) times the l2 ones.

    far_weighted_defect.py defect --fields=F90.pkl [--J=90 --M=33 --M2=35 --Lm=90 --N1=92 --J0=90,45] [--csv=data/far_weighted_defect.csv --label=NAME]     2 minutes at J 90
    far_weighted_defect.py refine --fields=F90.pkl --center=C.npz --out=NEW.npz [--steps=2 --Mc=73 --L=130 --N=96]     Newton steps with F in 200 bits; the center stays float64
    far_weighted_defect.py allowed --a=2.68e-7 --b=0.5447 --c=0.0707 --d=0.7241 --adag=8.9002e7 --kz2=7656 [--block=2.50e-16 --rest=3.43e-16]     the best lambda, the R it allows
    far_weighted_defect.py check --fields=F90.pkl --center=C.npz [--mutate=plain|sign|omega]     X'(F(x0 + d) - F(x0)) = -d for a planted d, J 12, a minute

F90.pkl is the enclosure `far_weighted_cert.py fields` writes; run from solver/inner_conv."""
import csv
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--")); CMD = sys.argv[1] if len(sys.argv) > 1 else "check"; sys.argv = sys.argv[:1]
import far_weighted_block as fb  # noqa: E402
import far_weighted_cert as fc  # noqa: E402
import far_weighted_whole as fwh  # noqa: E402
from flint import acb, arb, ctx  # noqa: E402

T0 = time.time()
opt = lambda k, d: type(d)(KW.get(k, d))
say = lambda s: print(f"[{time.time() - T0:.0f} s] {s}", flush=True)
l2 = lambda A: float(np.sqrt((np.abs(A) ** 2).sum()))


def residual(res, omega, e, J=None):
    """F = A_e(c Z) - Y as float64 values of 200-bit sums, array [power, harmonic + L]"""
    ctx.prec = 200; G = fc.fx_mul(res["c"], res["Z"]); Y = res["Y"]; w = arb(omega); sc = arb(2) ** -fc.PB; N, nh = Y.re.shape[0] - 1, Y.re.shape[1]; L = (nh - 1) // 2; F = np.zeros((N + 1, nh), complex)
    for p in range(N + 1 if J is None else J + 1):
        for i in range(nh):
            g = acb(arb(int(G.re[p, i])) * sc, arb(int(G.im[p, i])) * sc); y = acb(arb(int(Y.re[p, i])) * sc, arb(int(Y.im[p, i])) * sc)
            if not (g == 0 and y == 0): F[p, i] = complex((((1 + e * (2 * p + 1)) / acb(2 * p + 1, (i - L) * w)) * g - y).mid())
    return F


class Block:
    """the block of 1 - dPhi with the pin row and its float64 inverse; rows (jr, mr), weights of H for J0"""
    def __init__(s, fl, J, M, M2, Lm, N1):
        mt = fb.section(fl, J, M, M2, Lm, N1); W = fwh.Whole(mt, J, M, fwh.wfun("H", 2.0, 90.0)); rb = W.rb; s.J, s.M = J, M; s.jr, s.mr = mt.jr[rb].copy(), mt.mr[rb].copy(); n = len(rb)
        A = np.zeros((n + 1, n + 1), complex); A[np.arange(n), np.arange(n)] = 1; col = {(int(q), int(v)): i for i, (q, v) in enumerate(zip(*mt.cols))}
        for k in range(n): c = col[(int(s.jr[k]), abs(int(s.mr[k])))]; A[:n, k] -= mt.V[rb, c] if s.mr[k] > 0 else mt.V[W.flip[rb], c].conj()
        A[:n, n] = -mt.V[rb, -1]; A[n, np.nonzero((s.jr == 0) & (np.abs(s.mr) == 1))[0]] = 1; s.X = np.linalg.inv(A); s.err = float(np.abs(np.eye(n + 1) - s.X @ A).max())

    def read(s, z, x):
        """a vector of the center file's layout as Taylor coefficients of the block at r = 1/25, both signs, and omega: the inverse of `moved`"""
        K = (int(z["M"]) + 1) // 2; f = (0.04 / float(z["rho"])) ** s.jr; i = 2 * (s.jr * K + (np.abs(s.mr) - 1) // 2); return np.append(f * (x[i] + 1j * np.sign(s.mr) * x[i + 1]), x[-1])

    def solve(s, F): L = (F.shape[1] - 1) // 2; return s.X @ np.append(F[s.jr, L + s.mr], 0.0)

    def norms(s, F, J0):
        """||F||, its part outside the block, ||X'PF||_w and |omega part|"""
        L = (F.shape[1] - 1) // 2; p = np.arange(F.shape[0])[:, None]; mu = np.abs(np.arange(-L, L + 1))[None, :]; wt = (1 + (p + mu) / J0) ** 2; v = s.solve(F)
        return dict(F=l2(F * wt), rest=l2(F * wt * ~((p <= s.J) & (mu <= s.M))), Y=l2(v[:-1] * (1 + (s.jr + np.abs(s.mr)) / J0) ** 2), omega=float(abs(v[-1])))


def show(o, lab, J0): say(f"{lab} J0 {J0:g}: ||F|| {o['F']:.4e} (outside the block {o['rest']:.3e}); ||X'F|| Y part {o['Y']:.4e}, omega part {o['omega']:.4e}, sum {o['Y'] + o['omega']:.4e}")


def center_fields(path, N, L, tol=1e-26):
    """the arrays of the center's fields by the iteration of fc.solve_fields, without its remainder: a bound needs `far_weighted_cert.py fields`"""
    fc.setup(N, L, 1.02, 0.2); ct = fc.Center(path, N, L); Y = fc.Fx.of_acb(ct.rows); E = fc.fx_H(fc.fx_scale(fc.fx_mul(Y, Y), arb(1) / 2), ct.e1).mid()
    for _ in range(40):
        Gm, c, W, Z, P = fc.G_map(E, Y, ct, parts=True); d = fc.fx_add(Gm, E, 1, -1).norm_arr(); E = Gm.mid()
        if "verbose" in KW: say(f"fields: change {d:.2e}")
        if d < tol: return ct, dict(Y=Y, c=c, Z=Z)
    raise SystemExit(f"the fields' iteration stopped at {d:.1e}")


def moved(z, blk, v, sign=1.0):
    """the center file's arrays with sign * v (Taylor coefficients of the block at r = 1/25, positive harmonics, and omega) added"""
    J, K = int(z["J"]), (int(z["M"]) + 1) // 2; x = z["x"].copy(); f = (float(z["rho"]) / 0.04) ** np.arange(J + 1)
    for k in np.nonzero(blk.mr > 0)[0]: i = 2 * (blk.jr[k] * K + (blk.mr[k] - 1) // 2); x[i:i + 2] += sign * f[blk.jr[k]] * np.array([v[k].real, v[k].imag])
    x[-1] += sign * v[-1].real; return dict(z, x=x)


def refine():
    fl = fb.load_fields(KW["fields"]); J, L, N = opt("J", 90), opt("L", 130), opt("N", 96); full = Block(fl, J, opt("Mc", 73), opt("Mc", 73) + 2, L, N - 2); say(f"full block inverted, error {full.err:.1e}")
    z = dict(np.load(KW["center"])); J0s = [float(v) for v in KW.get("J0", "90,45").split(",")]
    for it in range(opt("steps", 2) + 1):
        np.savez(KW["out"], **z); ct, res = center_fields(KW["out"], N, L); F = residual(res, ct.omega, ct.e)
        for J0 in J0s: show(full.norms(F, J0), f"step {it}, block of {full.M} harmonics,", J0)
        if it < opt("steps", 2): z = moved(z, full, full.solve(F))
    say("saved " + KW["out"]); return 0


def defect():
    res = fb._Unpickler(open(KW["fields"], "rb")).load(); fl = fb.load_fields(KW["fields"]); J, M = opt("J", 90), opt("M", 33); fc.setup(res["N"], res["L"], res["X"], res["SG"]); F = residual(res, res["omega"], arb(1) / 98)
    b = Block(fl, J, M, opt("M2", M + 2), opt("Lm", 90), opt("N1", J + 2)); rows = []
    for J0 in [float(v) for v in KW.get("J0", "90,45").split(",")]:
        o = b.norms(F, J0); show(o, f"J {J} M {M}", J0); rows.append(dict(center=KW.get("label", os.path.basename(KW["fields"])), J=J, M=M, J0=int(J0), F=f"{o['F']:.4e}", F_outside=f"{o['rest']:.4e}", XF_Y=f"{o['Y']:.4e}", XF_omega=f"{o['omega']:.4e}", XF_sum=f"{o['Y'] + o['omega']:.4e}"))
    if "csv" in KW:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as fh: w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n"); (w.writeheader() if new else None); w.writerows(rows)
    return 0


def allowed():
    a, b, c, d, dag, kz2, rb, rf = (float(KW.get(k, 0)) for k in ("a", "b", "c", "d", "adag", "kz2", "block", "rest")); s2 = np.sqrt(2); lam = np.geomspace(0.05, 50, 20001)
    Z = np.maximum(s2 * (a + b / lam), lam * c + d); room = np.where(Z < 1, (1 - np.minimum(Z, 1)) ** 2 / (2 * s2 * dag * kz2 * (1 + 1 / lam ** 2)), 0.0); R = np.maximum(rb, lam * rf); i = int(np.argmax(room / R if rb or rf else room))
    print(f"lambda {lam[i]:.3f}: Z {Z[i]:.4f}, allowed R {room[i]:.3e}" + (f", R {R[i]:.3e}, ratio {room[i] / R[i]:.3g}" if rb or rf else "")); return 0


def check():
    mut = KW.get("mutate", ""); J, M, L, Jc = 12, 9, 76, 16; N = Jc + 2; bad = 0; tmp = KW.get("tmp", os.path.join(os.environ.get("TMPDIR", "/tmp"), f"far_weighted_defect_{os.getpid()}.npz"))
    b = Block(fb.load_fields(KW["fields"]), J, M, M + 2, L, N); z = dict(np.load(KW["center"])); K = (int(z["M"]) + 1) // 2; z.update(J=np.array(Jc), x=np.append(z["x"][:2 * K * (Jc + 1)], z["x"][-1])); rng = np.random.default_rng(3); v = np.zeros(len(b.jr) + 1, complex)
    for k in np.nonzero(b.mr > 0)[0]:
        a = complex(*rng.standard_normal(2)) * 1e-11 * 0.5 ** b.jr[k] * 0.7 ** b.mr[k]; a = 1j * a.imag if b.jr[k] == 0 and b.mr[k] == 1 else a; v[k] = a; v[np.nonzero((b.jr == b.jr[k]) & (b.mr == -b.mr[k]))[0][0]] = a.conjugate()
    v[-1] = 1e-11; out, xs = [], []
    for d in (0.0, 1.0): zz = moved(z, b, v, d); xs.append(zz["x"]); np.savez(tmp, **zz); ct, res = center_fields(tmp, N, L); out.append((residual(res, ct.omega, ct.e, J), ct.omega))
    dF = out[1][0] - out[0][0]; got = -b.solve(dF) * (-1.0 if mut == "sign" else 1.0); got = -np.append(dF[b.jr, L + b.mr], 0.0) if mut == "plain" else got; want = b.read(z, xs[1] - xs[0])
    if mut == "omega": got[-1] = 0.0
    wt = np.append((1 + (b.jr + np.abs(b.mr)) / 90.0) ** 2, 1.0); rel = l2((got - want) * wt) / l2(want * wt); ok = rel < 1e-5; bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} X'(F(x0 + d) - F(x0)) = -d: relative error {rel:.2e} (|d| {l2(want * wt):.3e})")
    o = b.norms(out[1][0], 90.0); ok = abs(o["omega"] - abs(want[-1])) < 1e-3 * abs(want[-1]) * (0 if mut == "omega" else 1); bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} norms: the planted step's omega part {o['omega']:.6e} against {abs(want[-1]):.6e}")
    print("exit", int(bad > 0), f"{time.time() - T0:.0f} s"); return int(bad > 0)


if __name__ == "__main__": sys.exit(dict(defect=defect, refine=refine, allowed=allowed, check=check)[CMD]())
