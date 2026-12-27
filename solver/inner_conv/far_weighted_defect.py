#!/usr/bin/env python3
"""far_weighted_defect.py: the center's defect after the approximate inverse, X'F, at D = 100 in the weighted norm (#89, proof/A_far_d100.md), and a refinement of the center.

Lemma 2 of proof/A_all.md needs R >= ||X'F(x0)||, where X' inverts the block (powers <= J, harmonics <= M, and omega) and is 1 elsewhere, and closes when
R < (1 - Z)^2 / (2 C). The norm is |x|_* = max(|x_B|, lambda ||x_F||_w), |x_B|^2 = ||Y_B||_w^2 + omega^2, the one of a, b, c, d and a_dag. K Z2~ is for ||Y||_w + |omega|,
which is at most G(lambda) |x|_* (`mixed`), so C = a_dag K Z2~ G^2 and R = max(|X'P F|, lambda ||(1 - P)F||_w). F = A_e(c Z) - Y comes from the fields' fixed point arrays in 200 bits, X' from the float64 section: *numerical evidence*, except for `bound`, which holds for every X' with |1 - X'A| <= a, A the exact block, and bounds
everything it uses (section 3 of proof/A_far_weighted_block.md gives the float block's errors). `check` tests G on random vectors and on the one that reaches it.

    far_weighted_defect.py defect --fields=F90.pkl [--J=90 --M=33 --M2=35 --Lm=90 --N1=92 --J0=90,45] [--csv=data/far_weighted_defect.csv --label=NAME]     2 minutes at J 90
    far_weighted_defect.py refine --fields=F90.pkl --center=C.npz --out=NEW.npz [--steps=2 --Mc=73 --L=130 --N=96]     Newton steps with F in 200 bits; the center stays float64
    far_weighted_defect.py allowed --a=2.68e-7 --b=0.5447 --c=0.0707 --d=0.7241 --adag=8.9002e7 --kz2=7656 [--block=1.79e-16 --rest=3.43e-16]     the best lambda, the R it allows
    far_weighted_defect.py check --fields=F90.pkl --center=C.npz [--mutate=plain|sign|omega|norm]     X'(F(x0 + d) - F(x0)) = -d for a planted d, J 12, and G; a minute
    far_weighted_defect.py bound --fields=F90.pkl --center=C.npz [--fields_x=F90X12.pkl --out=XF.json --J=90 --M=33 --L=220 --J0=90 --Lm=131 --a=0.02]     |X'P F| and ||(1 - P)F|| in balls, 6 minutes
    far_weighted_defect.py check_bound --fields=F90.pkl --center=C.npz [--mutate=cut|power|section|value|kappa]     its four parts at J 12, a minute

F90.pkl is the enclosure `far_weighted_cert.py fields` writes; run from solver/inner_conv."""
import csv
import hashlib
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--")); CMD = sys.argv[1] if len(sys.argv) > 1 else "check"; sys.argv = sys.argv[:1]
import far_weighted_block as fb  # noqa: E402
import far_weighted_cert as fc  # noqa: E402
import far_weighted_whole as fwh  # noqa: E402
from flint import acb, arb, ctx, fmpz_poly  # noqa: E402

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


def show(o, lab, J0): say(f"{lab} J0 {J0:g}: ||F|| {o['F']:.4e} (outside the block {o['rest']:.3e}); |X'PF| {np.hypot(o['Y'], o['omega']):.4e}: Y part {o['Y']:.4e}, omega part {o['omega']:.4e}")


def mixed(lam):
    """G^2, G the largest ||Y||_w + |omega| over max(|(Y_B, omega)|, lambda ||Y_F||_w) = 1: the largest sqrt(y^2 + 1/lambda^2) + sqrt(1 - y^2) over 0 <= y <= 1"""
    lam = np.asarray(lam, float); return np.where(lam <= 1, (1 + 1 / lam) ** 2, 2 * (1 + 1 / lam ** 2))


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
        o = b.norms(F, J0); show(o, f"J {J} M {M}", J0); rows.append(dict(center=KW.get("label", os.path.basename(KW["fields"])), J=J, M=M, J0=int(J0), F=f"{o['F']:.4e}", F_outside=f"{o['rest']:.4e}", XF_Y=f"{o['Y']:.4e}", XF_omega=f"{o['omega']:.4e}", XF=f"{np.hypot(o['Y'], o['omega']):.4e}"))
    if "csv" in KW:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as fh: w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n"); (w.writeheader() if new else None); w.writerows(rows)
    return 0


def mul_mod(f, g):
    """fc.fx_mul modulo the powers above N, whose terms never reach the rows below; harmonics beyond L stay in the remainder"""
    N, L, S = fc.Fx.N, fc.Fx.L, fc.Wt.S; poly = lambda a: fmpz_poly([w for row in a for w in [int(v) for v in row] + [0] * (S - len(row))]); cols = np.arange(S) - 2 * L
    fr, fi, gr, gi = poly(f.re), poly(f.im), poly(g.re), poly(g.im); x, y = fr * gr, fi * gi; z = (fr + fi) * (gr + gi) - x - y; n = (N + 1) * S
    def mat(pl): c = [int(v) for v in pl.coeffs()][:n]; return np.array(c + [0] * (n - len(c)), dtype=object).reshape(N + 1, S)
    R, I = mat(x - y), mat(z); inb = np.abs(cols) <= L; Om = np.power(fc.Wt.X, np.arange(N + 1.0))[:, None] * np.exp(fc.Wt.SG * np.abs(cols.astype(float)))[None, :] * fc.MARG
    fl = lambda A: np.frompyfunc(float, 1, 1)(A).astype(float) * (fc.ULP * fc.ULP); mod = np.hypot(fl(R), fl(I)) * Om; mod[:, np.abs(cols) > 2 * L] = 0.0
    out = float(mod[:, ~inb].sum()) * fc.MARG * (0.0 if KW.get("mutate") == "cut" else 1.0)
    return fc.Fx(R[:, inb] >> fc.PB, I[:, inb] >> fc.PB, (out + 1.5 * fc.ULP * float(fc.omega(N, L).sum()) + f.e * g.norm_arr() + g.e * f.norm_arr() + f.e * g.e) * fc.MARG)


def rows_in_balls(center, J, L, X=1.0, SG=0.02):
    """the enclosure of c Z modulo the powers above J + 1 (row p of F needs powers <= p + 1 of Y and W) and the function that reads F at (p, mu) from it as (float64 value, its error)"""
    N = J + (KW.get("mutate") != "power"); old = fc.fx_mul, fc.fx_diag_rows

    def diag_mod(f, vals, shift=0):
        if shift: re, im = f.re.copy(), f.im.copy(); re[-1] = 0; im[-1] = 0; f = fc.Fx(re, im, f.e)
        return old[1](f, vals, shift)
    ctx.prec = 200; fc.setup(N, L, X, SG); ct = fc.Center(center, N, L); fc.fx_mul, fc.fx_diag_rows = mul_mod, diag_mod
    try: res = fc.solve_fields(ct, tol=1e-32, iters=40, verbose="verbose" in KW); G = mul_mod(res["c"], res["Z"])
    finally: fc.fx_mul, fc.fx_diag_rows = old
    e = arb(1) / 98; w = arb(ct.omega); Y = res["Y"]; sc = arb(2) ** -fc.PB; at = lambda A, p, i: acb(arb(int(A.re[p, i])) * sc, arb(int(A.im[p, i])) * sc)

    def read(p, mu): v = (1 + e * (2 * p + 1)) / acb(2 * p + 1, mu * w) * at(G, p, L + mu) - at(Y, p, L + mu); m = complex(v.mid()); return m, float((v - acb(arb(m.real), arb(m.imag))).abs_upper()) * fc.MARG
    return ct, G.e, read, (X, SG)


def exact_block(fl, J, M, Lm, J0):
    """the float block A of the section to harmonic Lm, its float inverse X, bounds of |X| and |1 - X A_exact|, and of |A_exact - A|, in the norm sqrt(||Y||_w^2 + omega^2)"""
    mt = fb.section(fl, J, M, M + 2, Lm, J + 2); W = fwh.Whole(mt, J, M, fwh.wfun("H", 2.0, float(J0))); W.block(); X, A, wB = W.X, W.Mx, W.wB; sc = wB[:, None] / wB[None, :]; n = W.n; g = 4 * fb.gam(n + 8)
    nX = fb.op_upper(X * sc)[0] + fb.wround(X * sc); a = (l2((np.eye(n + 1) - X @ A) * sc) + l2(g * (np.abs(X) @ np.abs(A) + np.eye(n + 1)) * sc)) * (1 + 1e-9)
    E = fb.errors(fl, mt, J, M, M + 2, Lm, J0, 2.0); err = float(np.hypot(E["round"] + 2 * E["iter"] + E["field"] + E["leave_bb"], E["round_omega"] + 2 * E["iter_omega"] + E["field_omega"] + E["leave_omega_b"])) * (0.0 if KW.get("mutate") == "section" else 1.0)
    return dict(X=X, A=A, wB=wB, jr=mt.jr[W.rb], mr=mt.mr[W.rb], nX=nX, a=a + nX * err, err=err, g=g)


def row_weight(ct, J, M, J0, norm):
    """kappa: ||A_e v||_w on the block is at most kappa times the l1 norm sum |v_{p,m}| X^p e^{SG |m|} of the array, (X, SG) = norm"""
    X, SG = (fc.Wt.X, fc.Wt.SG) if KW.get("mutate") == "kappa" else norm
    return max((1 + (p + m) / J0) ** 2 * X ** -p * np.exp(-SG * m) for p in range(J + 1) for m in range(1, M + 1)) * float(fc.alpha_sup(ct.e, ct.omega, 0, True).upper()) * fc.MARG


def outside_in_balls(res, sha, J, M, J0):
    """||(1 - P)F||_w from an enclosure, best at X 1.2 whose remainder is about 1e-20: `y0_cert` of far_weighted_block.py without the block's entries"""
    assert res["center_sha256"] == sha, "fields_x belongs to another center"; ctx.prec = 200; fc.setup(res["N"], res["L"], res["X"], res["SG"]); N, L = res["N"], res["L"]; e = arb(1) / 98; w = arb(res["omega"]); G = fc.fx_mul(res["c"], res["Z"]); Y = res["Y"]; sc = arb(2) ** -fc.PB; tot = 0.0
    at = lambda A, p, i: acb(arb(int(A.re[p, i])) * sc, arb(int(A.im[p, i])) * sc)
    for p in range(N + 1):
        for i in range(2 * L + 1):
            if (p <= J and abs(i - L) <= M) or not (G.re[p, i] or G.im[p, i] or Y.re[p, i] or Y.im[p, i]): continue
            tot += (float(((1 + e * (2 * p + 1)) / acb(2 * p + 1, (i - L) * w) * at(G, p, i) - at(Y, p, i)).abs_upper()) * (1 + (p + abs(i - L)) / J0) ** 2) ** 2
    return (np.sqrt(tot) + float(fc.alpha_sup(e, res["omega"], 0, True).upper()) * fc.kappa(J0, 2, res["X"], res["SG"], 0.0) * float(G.e)) * (1 + 1e-9) * fc.MARG


def bound():
    J, M, L, J0, Lm = opt("J", 90), opt("M", 33), opt("L", 220), opt("J0", 90.0), opt("Lm", 131); a1 = opt("a", 0.02); sha = hashlib.sha256(open(KW["center"], "rb").read()).hexdigest()
    assert sha == fb._Unpickler(open(KW["fields"], "rb")).load()["center_sha256"], "the fields belong to another center"
    rest = outside_in_balls(fb._Unpickler(open(KW["fields_x"], "rb")).load(), sha, J, M, J0) if "fields_x" in KW else None; ct, rem, read, norm = rows_in_balls(KW["center"], J, L); say(f"c Z modulo power {J + 2}: remainder {rem:.2e}"); B = exact_block(fb.load_fields(KW["fields"]), J, M, Lm, J0); assert B["a"] < 1
    say(f"block of {len(B['jr'])} rows: |X''| <= {B['nX']:.5e}, |1 - X''A| <= {B['a']:.2e} (section off by {B['err']:.1e})"); F, dF = np.zeros(len(B["wB"]), complex), np.zeros(len(B["wB"]))
    for k, (p, mu) in enumerate(zip(B["jr"], B["mr"])): F[k], dF[k] = read(int(p), int(mu))
    kap = row_weight(ct, J, M, J0, norm)
    val = l2(B["X"] @ F * B["wB"]); rnd = l2(B["g"] * (np.abs(B["X"]) @ np.abs(F)) * B["wB"]); tail = B["nX"] * (kap * rem + l2(dF * B["wB"])); top = (1 + a1) / (1 - B["a"]) * (val + rnd + tail) * (1 + 1e-9)
    say(f"|X''P F|: value {val:.4e}, rounding {rnd:.2e}, remainder {tail:.2e}"); say(f"J {J} M {M} J0 {J0:g}: |X'P F| <= {top:.4e} for every X' with |1 - X'A| <= {a1}, center {sha[:16]}")
    if rest is not None: say(f"||(1 - P)F||_w <= {rest:.4e}")
    if "out" in KW: json.dump(dict(center=os.path.basename(KW["center"]), center_sha256=sha, J=J, M=M, J0=int(J0), L=L, Lm=Lm, a=a1, block=top, rest=rest, remainder=rem, a_dag=B["nX"], a_section=B["a"], n=len(B["jr"])), open(KW["out"], "w"), indent=1)
    return 0


def check_bound():
    """on the center cut to powers <= J = 12 and harmonics <= 21: the remainder holds what a larger L adds; the rows equal those of `center_fields`; the block's error holds what a larger Lm adds"""
    mut = KW.get("mutate", ""); J, M, bad = 12, 9, 0; tmp = KW.get("tmp", os.path.join(os.environ.get("TMPDIR", "/tmp"), f"far_weighted_bound_{os.getpid()}.npz")); z = dict(np.load(KW["center"])); K = (int(z["M"]) + 1) // 2
    z.update(J=np.array(J), M=np.array(21), x=np.append(z["x"][:2 * K * (J + 1)].reshape(J + 1, K, 2)[:, :11].ravel(), z["x"][-1])); np.savez(tmp, **z); r1, r2 = rows_in_balls(tmp, J, 24), rows_in_balls(tmp, J, 100); at = [(p, m) for p in range(J + 1) for m in range(-M, M + 1) if m % 2]
    v1, v2 = (np.array([r[2](p, m)[0] for p, m in at]) for r in (r1, r2)); top = float(sum(abs(b - a) * np.exp(0.02 * abs(m)) for (p, m), a, b in zip(at, v1, v2))); ok = 1e-15 < top <= r1[1]; bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} harmonics to 24 or 100: the rows differ by {top:.2e}, remainder {r1[1]:.2e}")
    KW.pop("mutate", None); ct, res = center_fields(tmp, 18, 100); F = residual(res, ct.omega, ct.e, J); w2 = np.array([F[p, 100 + m] for p, m in at]) * (1.001 if mut == "value" else 1.0); rel = l2(w2 - v2) / l2(w2); ok = rel < 1e-9; bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} the rows of F against the iteration with powers to 18: relative difference {rel:.1e}"); KW["mutate"] = mut
    fl = fb.load_fields(KW["fields"]); B1, B2 = exact_block(fl, J, M, 21, 90.0), exact_block(fl, J, M, 90, 90.0); (X, SG), al = r2[3], float(fc.alpha_sup(r2[0].e, r2[0].omega, 0, True).upper()); sc = B1["wB"][:, None] / B1["wB"][None, :]; d = float(np.linalg.norm((B2["A"] - B1["A"]) * sc, 2)); ok = 1e-14 < d <= B1["err"]; bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} section to harmonic 21 or 90: the block differs by {d:.2e}, bound {B1['err']:.2e}")
    kap, need = row_weight(r2[0], J, M, 90.0, r2[3]), max(al * (1 + (p + abs(m)) / 90.0) ** 2 / (X ** p * np.exp(SG * abs(m))) for p, m in at); ok = need <= kap; bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} the weight of the remainder in the rows, one entry at a time: {need:.4f}, kappa {kap:.4f}"); print("exit", int(bad > 0), f"{time.time() - T0:.0f} s"); return int(bad > 0)


def allowed():
    a, b, c, d, dag, kz2, rb, rf = (float(KW.get(k, 0)) for k in ("a", "b", "c", "d", "adag", "kz2", "block", "rest")); lam = np.geomspace(0.05, 50, 20001)
    Z = np.maximum(a + b / lam, lam * c + d); room = np.where(Z < 1, (1 - np.minimum(Z, 1)) ** 2 / (2 * dag * kz2 * mixed(lam)), 0.0); R = np.maximum(rb, lam * rf); i = int(np.argmax(room / R if rb or rf else room))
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
    o = b.norms(dF * (1.01 if mut == "omega" else 1.0), 90.0); ok = abs(o["omega"] - abs(want[-1])) < 1e-3 * abs(want[-1]); bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} norms: the planted step's omega part {o['omega']:.6e} against {abs(want[-1]):.6e}")
    for lam in (0.4, 1.0, 2.5):
        u = np.abs(rng.standard_normal((200000, 3))); s = np.maximum(np.hypot(u[:, 0], u[:, 1]), lam * u[:, 2]); top = float(((np.hypot(u[:, 0], u[:, 2]) + u[:, 1]) / s).max()); G = float(np.sqrt(mixed(lam) if mut != "norm" else 1 + 1 / lam ** 2))
        ok = 0.99 * G < top <= G * (1 + 1e-12); bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} G at lambda {lam}: {G:.5f}, largest of 200000 random vectors {top:.5f}")
    print("exit", int(bad > 0), f"{time.time() - T0:.0f} s"); return int(bad > 0)


if __name__ == "__main__": sys.exit(dict(defect=defect, refine=refine, allowed=allowed, bound=bound, check=check, check_bound=check_bound)[CMD]())
