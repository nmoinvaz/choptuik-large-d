#!/usr/bin/env python3
"""far_box_fft.py: the section's convolution products by a 2-D FFT, with a bound of their rounding (#89, proof/A_far_box.md section 2).

    far_box_fft.py estimate --fields=F.pkl [--N1=140 --Lm=216 --M2=158 --J=90 --M=29 --J0=90 --mu=2 --kernel=exact|fft --out=OUT.json]
        what the rounding bound adds to a and b_N at the sizes of a case, from the fields alone (a priori norms of the chain, no section built)
    far_box_fft.py check --fields=F.pkl [--mutate=nobound|nopad|nokernel]
        the FFT section against nk_point.Matrices on the small case (J 8, M 5, M2 11, Lm 40, N1 20, J0 45), the same in complex64, the transform's own error against an exact DFT
    far_box_fft.py chunk --fields=F.pkl [--nc=96]
        the time of one product at full size, FFT against matmul

The products of the section, out[d, a] = sum_{l <= d, b} f[l][a - b] x[d - l, b] (nk_point.Matrices.mul), are done as ifft2(F * fft2(x)) on a grid of P powers and Q harmonics large enough
for no wrap-around into the kept rows. F, the kernel's transform, is computed once in balls (python-flint) and rounded once, so the kernel adds no transform error. The rounding of the
rest is normwise, not entrywise: Lemma F of the note.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
_argv = sys.argv; sys.argv = sys.argv[:1]
import far_weighted_block as fb  # noqa: E402
sys.argv = _argv
from flint import acb, acb_mat, arb, ctx  # noqa: E402

GE = 16.0          # relative rounding of one elementwise stage (an operand array's entry, one product, one sum), in units of u


def gam(n, u):
    return n * u / (1 - n * u)


def fast_size(m, pow2=False):
    while True:
        k = m
        for p in ((2,) if pow2 else (2, 3, 5)):
            while k % p == 0: k //= p
        if k == 1: return m
        m += 1


def fft_eps(P, Q, mu_u, u):
    """eps of the 2-D transform, relative to the 2-norm of its result: theta_P + theta_Q + theta_P theta_Q, theta_N = L eta/(1 - L eta), L = ceil(log2 N), eta = mu + gamma_4 (sqrt 2 + mu),
    mu = mu_u u the error of the twiddle factors (Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., Theorem 24.2 for the radix-2 transform (*unverified*: stated from memory,
    the book was not read); numpy's mixed-radix transform of these sizes is assumed to obey it, which `check` tests against an exact DFT)"""
    mu = mu_u * u; eta = mu + gam(4, u) * (np.sqrt(2.0) + mu)
    th = lambda N: (lambda x: x / (1 - x))(np.ceil(np.log2(N)) * eta)
    return th(P) + th(Q) + th(P) * th(Q)


def conv_factor(Phi, d, eps, u):
    """the bound of the rounding of one FFT convolution, per unit of the 2-norm of its input (Lemma F): Phi the largest modulus of the stored kernel transform, d the largest distance of the
    stored transform to the exact one, eps the transform's relative error, kappa = sqrt2 gamma_2 the complex product's"""
    kap = np.sqrt(2.0) * gam(2, u)
    return ((eps * (1 + kap) * (1 + eps) + kap * (1 + eps) + eps) * Phi + d) * (1 + 2 * u) * 1.001


def kernel_transform(f, P, Q, u, prec=120):
    """the 2-D DFT (numpy's forward sign) of the array f[l][k], powers l, harmonics k = -h..h (index k + h), on a grid P x Q, in balls, rounded once to the working precision:
    (F as a complex array, the largest modulus of the rounded entries (rounded up), the largest distance of an entry to the exact value, rounded up)"""
    old = ctx.prec; ctx.prec = prec
    try:
        nF, w = f.shape; h = w // 2; pi = arb.pi()
        tP = [(acb(0, -2) * pi * k / P).exp() for k in range(P)]; tQ = [(acb(0, -2) * pi * k / Q).exp() for k in range(Q)]
        A = acb_mat(P, nF, [tP[(p * l) % P] for p in range(P) for l in range(nF)])
        B = acb_mat(w, Q, [tQ[(q * k) % Q] for k in range(-h, h + 1) for q in range(Q)])
        Fm = acb_mat(nF, w, [acb(float(z.real), float(z.imag)) for z in f.ravel()])
        ent = (A * Fm * B).entries(); re = np.array([float(z.real.mid()) for z in ent]); im = np.array([float(z.imag.mid()) for z in ent])
        rr = np.array([float(z.real.rad()) for z in ent]); ri = np.array([float(z.imag.rad()) for z in ent])
    finally: ctx.prec = old
    dt = np.complex64 if u > 1e-10 else np.complex128; F = (re + 1j * im).astype(dt); Fre, Fim = F.real.astype(float), F.imag.astype(float)
    err = np.hypot(np.abs(Fre - re) + rr * 1.01, np.abs(Fim - im) + ri * 1.01)
    return F.reshape(P, Q), float(np.abs(F.astype(complex)).max()) * (1 + 1e-15) * 1.001, float(err.max()) * 1.001


class FFTMats(fb.fwh.Mats):
    """far_weighted_whole.Mats with the products of `mul` by a 2-D FFT over (power, harmonic). unit stays the exact copies; propagate (the --cut path) is refused.
    Class settings: dt (complex or complex64), u (the unit roundoff of dt), mu_u, group (columns per transform), pow2 (grid sizes powers of two), mut (a mutation)"""
    u = 2.0 ** -53; mu_u = 2.0; group = 24; pow2 = False; mut = None
    def _setup(s):
        N1 = s.N1; nF = min(N1 + 2, min(len(f) for f in s.f.values())); h = max(f.shape[1] // 2 for f in s.f.values())
        P = fast_size(N1 + 2 + nF - 1, s.pow2); Q = fast_size(int(np.abs(s.o).max()) + h + int(np.abs(s.v).max()) + 1, s.pow2)
        if s.mut == "nopad": P = N1 + 2
        s.P, s.Q = P, Q; s.eps = fft_eps(P, Q, s.mu_u, s.u); s.K, s.Phi, s.dk, s.log = {}, {}, {}, []
    def _kernel(s, name):
        if name not in s.K:
            f = s.f[name]; nF = min(s.N1 + 2, len(f)); F, Phi, d = kernel_transform(f[:nF], s.P, s.Q, s.u); s.K[name], s.Phi[name], s.dk[name] = F, Phi, d * (0.0 if s.mut == "nokernel" else 1.0)
        return s.K[name]
    def propagate(s, d): raise NotImplementedError("the FFT section does not take --cut")
    def mul(s, name, ra, rb, X):
        if not hasattr(s, "P"): s._setup()
        P, Q = s.P, s.Q; K = s._kernel(name); n, nb, nc = X.shape; dt = np.dtype(s.dt); out = np.zeros((n, len(ra), nc), dt); bi, ai = rb % Q, ra % Q; mx = 0.0
        for c0 in range(0, nc, s.group):
            Xg = X[:, :, c0:c0 + s.group].astype(dt, copy=False); g = Xg.shape[2]; mx = max(mx, float(np.sqrt((np.abs(Xg.astype(complex)) ** 2).sum((0, 1))).max()))
            Xp = np.zeros((g, P, Q), dt); Xp[:, :n, bi] = Xg.transpose(2, 0, 1); Y = np.fft.fft2(Xp, axes=(1, 2)); Y *= K; Y = np.fft.ifft2(Y, axes=(1, 2))
            out[:, :, c0:c0 + g] = Y[:, :n, ai].transpose(1, 2, 0)
        s.log.append((name, mx * (1 + 1e-9), nc)); return out
    def rounding(s, wrow, wcol, in_cols):
        """a bound of the weighted Frobenius norm of the rounding of V's columns (both signs counted): the rows weighted by at most wrow, column i by 1/wcol[i], only the columns with in_cols[i].
        Each piece of columns has one bound per column, from the recursion of the sweep with the logged norms of the products' inputs (Lemma F and its use, section 2)"""
        u, eps = s.u, s.eps; gE = GE * u * 1.01 * (0.0 if s.mut == "nobound" else 1.0); Phi, dk = s.Phi, s.dk; cf = {k: conv_factor(Phi[k], dk[k], eps, u) * (0.0 if s.mut == "nobound" else 1.0) for k in Phi}
        bmax = float(np.abs(s.b).max()); amax = float(np.abs(s.a).max()); hmax = float(np.abs(s.h).max()); iota = s.rf / 2
        nrm = lambda k: float(np.sqrt((np.abs(s.f[k][:s.N1 + 2]) ** 2).sum())); sY = hmax * nrm("Y1"); sZ = bmax * nrm("c")
        pieces, cur = [], []
        for e in s.log:
            cur.append(e)
            if e[0] == "c": pieces.append(cur); cur = []
        assert not cur, "a product is left over after the last piece"
        res, c0, tot = [], 0, 0.0
        for pc in pieces:
            nk = pc[0][2]; it = (len(pc) - 3) // 3; assert len(pc) == 3 * it + 3 and all(x[2] == nk for x in pc)
            ed = gE * sY
            for t in range(it):
                nkk, ndz, nd = pc[3 * t][1], pc[3 * t + 1][1], pc[3 * t + 2][1]
                ek = iota * ed + gE * nkk; edz = gE * sZ + bmax * (Phi["W"] * ek + cf["W"] * nkk) + gE * bmax * Phi["W"] * nkk
                ed = hmax * (Phi["Z1"] * edz + cf["Z1"] * ndz + Phi["R1"] * ed + cf["R1"] * nd) + gE * hmax * (sY + Phi["Z1"] * ndz + Phi["R1"] * nd)
            nkk, ndz = pc[-3][1], pc[-1][1]; assert (pc[-3][0], pc[-2][0], pc[-1][0]) == ("W", "G", "c")
            ek = iota * ed + gE * nkk; edz = gE * sZ + bmax * (Phi["W"] * ek + cf["W"] * nkk) + gE * bmax * Phi["W"] * nkk
            eP = amax * (Phi["G"] * ek + cf["G"] * nkk + Phi["c"] * edz + cf["c"] * ndz) + 2 * gE * amax * (Phi["G"] * nkk + Phi["c"] * ndz)
            sw = float((2.0 / wcol[c0:c0 + nk][in_cols[c0:c0 + nk]] ** 2).sum()); tot += wrow ** 2 * eP ** 2 * sw; res.append(dict(cols=nk, it=it, e_col=eP, sum_inv_w2=sw)); c0 += nk
        return float(np.sqrt(tot)) * 1.001, res


def weights(mt, J, M, J0):
    wf = fb.fwh.wfun("H", 2.0, float(J0)); cq, cn = mt.cols; wc = np.append(wf(cq, cn), 1.0); inb = np.append((cq <= J) & (cn <= M), True)
    return wf, wc, inb


def estimate():
    fl = fb.load_fields(KW["fields"]); N1 = int(KW.get("N1", 140)); Lm = int(KW.get("Lm", 216)); M2 = int(KW.get("M2", 158)); J = int(KW.get("J", 90)); M = int(KW.get("M", 29)); J0 = float(KW.get("J0", 90))
    mit = int(KW.get("mit", 12)); mu_u = float(KW.get("mu", 2.0)); u = 2.0 ** -53; nF = N1 + 2
    h = max(v.shape[1] // 2 for v in fl.arr.values()); P = fast_size(N1 + 2 + nF - 1); Q = fast_size(2 * Lm + h + 1); eps = fft_eps(P, Q, mu_u, u); e = float(fl.e); r = float(fl.r); w = float(fl.omega)
    j = np.arange(N1 + 2)[:, None]; o = np.arange(-Lm + 1, Lm + 1, 2); bmax = float(np.abs(2 * (j + 1) / (2 * j + 2 + 1j * o[None] * w) / r).max()); amax = float(np.abs((1 + e * (2 * j + 1)) / (2 * j + 1 + 1j * o[None] * w)).max())
    nm = {}
    for k in ("W", "Z1", "R1", "G", "c"):
        A = fl.arr[k][:N1 + 2]; F = np.fft.fft2(A, s=(P, Q), axes=(0, 1)); nm[k] = dict(l2=float(np.sqrt((np.abs(A) ** 2).sum())), Phi=float(np.abs(F).max()))
    d = lambda k: u * nm[k]["Phi"] * 1.01 if KW.get("kernel", "exact") == "exact" else eps * np.sqrt(P * Q) * nm[k]["l2"]
    cf = {k: conv_factor(nm[k]["Phi"], d(k), eps, u) for k in nm}; hmax = 1.0; iota = r / 2
    sY = float(np.sqrt((np.abs(fl.arr["Y1"][:N1 + 2]) ** 2).sum())); sZ = bmax * nm["c"]["l2"]; q2 = nm["Z1"]["Phi"] * bmax * nm["W"]["Phi"] * iota + nm["R1"]["Phi"]
    D = (sY + nm["Z1"]["Phi"] * sZ) / (1 - q2); kn = iota * D; dZn = sZ + bmax * nm["W"]["Phi"] * kn; ed = 0.0; gE = GE * u * 1.01
    for _ in range(mit): ed = q2 * ed + hmax * (cf["Z1"] * dZn + cf["R1"] * D + cf["W"] * bmax * nm["Z1"]["Phi"] * kn + gE * (sY + nm["Z1"]["Phi"] * dZn + nm["R1"]["Phi"] * D))
    ek = iota * ed; edz = bmax * (nm["W"]["Phi"] * ek + cf["W"] * kn)
    eP = amax * (nm["G"]["Phi"] * ek + cf["G"] * kn + nm["c"]["Phi"] * edz + cf["c"] * dZn) + 2 * gE * amax * (nm["G"]["Phi"] * kn + nm["c"]["Phi"] * dZn)
    wf = fb.fwh.wfun("H", 2.0, J0); wrow = float(wf(J, M)); mi = np.arange(1, M2 + 1, 2); jj, mm = np.repeat(np.arange(J + 2), len(mi)), np.tile(mi, J + 2); S = float(np.sqrt(2.0 * (1.0 / wf(jj, mm) ** 2).sum() + 2.0))
    out = dict(N1=N1, Lm=Lm, M2=M2, J=J, M=M, P=P, Q=Q, eps=eps, mu_u=mu_u, mit=mit, norms=nm, conv_factor=cf, bmax=bmax, amax=amax, q2=q2, D=D, kn=kn, dZn=dZn, e_P_col=eP, wrow=wrow, S=S,
               err_weighted=wrow * eP * S, a_dag=8.9002e7, adds=wrow * eP * S * 8.9002e7)
    print(json.dumps(out, indent=1, default=float))
    if "out" in KW: json.dump(out, open(KW["out"], "w"), indent=1, default=float)
    return 0


def exact_dft2(x):
    """the 2-D DFT of an array in balls, rounded to double: for the transform's own error"""
    old = ctx.prec; ctx.prec = 120
    try:
        P, Q = x.shape; pi = arb.pi(); tP = [(acb(0, -2) * pi * k / P).exp() for k in range(P)]; tQ = [(acb(0, -2) * pi * k / Q).exp() for k in range(Q)]
        A = acb_mat(P, P, [tP[(p * l) % P] for p in range(P) for l in range(P)]); B = acb_mat(Q, Q, [tQ[(q * k) % Q] for k in range(Q) for q in range(Q)])
        ent = (A * acb_mat(P, Q, [acb(float(z.real), float(z.imag)) for z in x.ravel()]) * B).entries()
        return np.array([complex(float(z.real.mid()), float(z.imag.mid())) for z in ent]).reshape(P, Q)
    finally: ctx.prec = old


def check():
    bad = []

    def ok(name, cond, val):
        print(f"{'ok  ' if cond else 'FAIL'} {name}: {val}", flush=True)
        if not cond: bad.append(name)
    print("numpy", np.__version__, "mutate", MUTATE, flush=True)
    fl = fb.load_fields(KW["fields"]); J, M, M2, Lm, N1, J0 = 8, 5, 11, 40, 20, 45
    FFTMats.mut = MUTATE; FFTMats.dt = complex; FFTMats.u = 2.0 ** -53; FFTMats.group = 7
    ref = fb.section(fl, J, M, M2, Lm, N1, 1e-15); t0 = time.time(); fm = FFTMats(fb.FloatFields(fl, N1), J, M2, Lm, N1, tol=1e-15); tf = time.time() - t0
    wf, wc, inb = weights(fm, J, M, J0); wr = wf(fm.jr, fm.mr); keep = np.ones(fm.nc, bool); wrow = float(wr.max())
    diff = lambda A, B: float(np.linalg.norm((A.V - B.V) * wr[:, None] / wc[None, :]) * np.sqrt(2.0))
    err = diff(fm, ref); bound, res = fm.rounding(wrow, wc, keep)
    ok("small case: the FFT section's difference to the matmul section (weighted Frobenius, both signs) is below the bound", err <= bound, (err, bound, f"P {fm.P} Q {fm.Q} pieces {len(res)} m_it {fm.m_it} {tf:.1f} s"))
    ok("small case: the bound is within 1e5 of the observed difference", bound <= 1e5 * max(err, 1e-300), bound / max(err, 1e-300))
    rng = np.random.default_rng(5); x = rng.standard_normal((32, 36)) + 1j * rng.standard_normal((32, 36)); X = np.fft.fft2(x); Xe = exact_dft2(x)
    ot = np.linalg.norm(X - Xe) / np.linalg.norm(Xe); e2 = fft_eps(32, 36, 2.0, 2.0 ** -53)
    ok("numpy's 2-D transform of 32 x 36 against an exact DFT: relative 2-norm error is below eps", ot <= e2, (ot, e2))
    x = np.zeros((288, 600), complex); x[0, 0] = 1; x[1::2, 1::3] = 1.0; x += rng.standard_normal(x.shape) * 1e-3
    X = np.fft.fft2(x); Xe = exact_dft2(x); ot = np.linalg.norm(X - Xe) / np.linalg.norm(Xe); e2 = fft_eps(288, 600, 2.0, 2.0 ** -53)
    ok("numpy's 2-D transform of 288 x 600 against an exact DFT: relative 2-norm error is below eps", ot <= e2, (ot, e2))
    FFTMats.dt = np.complex64; FFTMats.u = 2.0 ** -24; fm32 = FFTMats(fb.FloatFields(fl, N1), J, M2, Lm, N1, tol=1e-15); err32 = diff(fm32, ref); b32, _ = fm32.rounding(wrow, wc, keep)
    ok("small case in complex64: the difference to the complex128 matmul section is below the bound", err32 <= b32 and fm32.V.dtype == np.complex64, (err32, b32))
    ok("small case in complex64: the bound is within 1e5 of the observed difference", b32 <= 1e5 * max(err32, 1e-300), b32 / max(err32, 1e-300))
    def padded(f):
        h = f.shape[1] // 2; G = np.zeros((fm32.P, fm32.Q), complex); G[:min(N1 + 2, len(f)), np.arange(-h, h + 1) % fm32.Q] = f[:N1 + 2]; return G
    dev = max(float(np.abs(fm32.K[k].astype(complex) - np.fft.fft2(padded(fm32.f[k]))).max()) for k in fm32.K); dk = max(fm32.dk.values())
    ok("complex64 kernel transforms: the stored ones are within d of numpy's double transforms (1e-12 of the largest entry allowed for numpy's own error)", dev <= dk + 1e-12 * max(fm32.Phi.values()), (dev, dk))
    ok("complex64 kernel transforms: d is within 4 of the observed distance", dk <= 4 * dev, dk / max(dev, 1e-300))
    print(json.dumps(dict(err=err, bound=bound, err32=err32, bound32=b32, kernel_dev=dev, kernel_d=dk)))
    if bad: print("FAILED:", bad); return 1
    return 0


def chunk():
    fl = fb.load_fields(KW["fields"]); N1 = int(KW.get("N1", 140)); Lm = int(KW.get("Lm", 216)); nc = int(KW.get("nc", 96)); n = N1 + 1

    class Stub(FFTMats):
        def __init__(s):
            s.N1, s.f, s.Lm = N1, fb.FloatFields(fl, N1).f, Lm; s.o = np.arange(-Lm + 1, Lm + 1, 2); s.v = np.arange(-Lm, Lm + 1, 2)
    st = Stub(); rng = np.random.default_rng(2); X = rng.standard_normal((n, len(st.v), nc)) + 1j * rng.standard_normal((n, len(st.v), nc))
    t0 = time.time(); st.mul("W", st.o, st.v, X); tk = time.time() - t0; t0 = time.time(); Y = st.mul("W", st.o, st.v, X); tf = time.time() - t0
    t0 = time.time(); Z = fb.fwh.Mats.mul(st, "W", st.o, st.v, X); tm = time.time() - t0
    print(json.dumps(dict(nc=nc, P=st.P, Q=st.Q, t_fft_first=tk, t_fft=tf, t_matmul=tm, diff=float(np.abs(Y - Z).max()), fft_over_matmul=tf / tm)))
    return 0


def compare():
    fl = fb.load_fields(KW["fields"]); J, M, M2, Lm, N1, J0 = (int(KW[k]) for k in ("J", "M", "M2", "Lm", "N1", "J0")); FFTMats.group = int(KW.get("group", 24)); FFTMats.pow2 = KW.get("pow2") == "1"
    t0 = time.time(); ref = fb.section(fl, J, M, M2, Lm, N1, 1e-15); t_ref = time.time() - t0; t0 = time.time(); fm = FFTMats(fb.FloatFields(fl, N1), J, M2, Lm, N1, tol=1e-15); t_fft = time.time() - t0
    wf, wc, inb = weights(fm, J, M, J0); wr = wf(fm.jr, fm.mr); keep = np.ones(fm.nc, bool); wrow = float(wr.max()); wrow_blk = float(wr[(fm.jr <= J) & (np.abs(fm.mr) <= M)].max())
    err = float(np.linalg.norm((fm.V - ref.V) * wr[:, None] / wc[None, :]) * np.sqrt(2.0)); bound, res = fm.rounding(wrow, wc, keep); bblk, _ = fm.rounding(wrow_blk, wc, keep)
    out = dict(J=J, M=M, M2=M2, Lm=Lm, N1=N1, P=fm.P, Q=fm.Q, nc=fm.nc, t_matmul=t_ref, t_fft=t_fft, fft_over_matmul=t_fft / t_ref, err=err, bound_allrows=bound, bound_blockrows=bblk, m_it=fm.m_it)
    print(json.dumps(out)); return 0


def piece():
    """the FFT sweep of the first columns only (J small), at the sizes of a case: the time and the rounding bound from the logged norms, and what the bound adds to a and b_N if every piece's columns had the
    first piece's per-column bound (the pieces' norms differ little: they start from unit columns of the same fields)"""
    fl = fb.load_fields(KW["fields"]); J, M2, Lm, N1, J0 = (int(KW[k]) for k in ("J", "M2", "Lm", "N1", "J0")); FFTMats.group = int(KW.get("group", 24)); JF = int(KW.get("JF", 90))
    t0 = time.time(); fm = FFTMats(fb.FloatFields(fl, N1), J, M2, Lm, N1, tol=1e-15); t_fft = time.time() - t0
    wf = fb.fwh.wfun("H", 2.0, float(J0)); wrow = float(wf(JF, 29)); mi = np.arange(1, M2 + 1, 2); jj, mm = np.repeat(np.arange(JF + 2), len(mi)), np.tile(mi, JF + 2); S = float(np.sqrt(2.0 * (1.0 / wf(jj, mm) ** 2).sum() + 2.0))
    wc = np.append(wf(*fm.cols), 1.0); bound, res = fm.rounding(wrow, wc, np.ones(fm.nc, bool)); e_col = max(r["e_col"] for r in res); full = wrow * e_col * S
    print(json.dumps(dict(J=J, M2=M2, Lm=Lm, N1=N1, P=fm.P, Q=fm.Q, nc=fm.nc, t_fft=t_fft, m_it=fm.m_it, e_col=[r["e_col"] for r in res], err_weighted_full=full, adds_to_a_and_bN=full * float(KW.get("a_dag", 8.9002e7)), rem=fm.rem)))
    return 0


def table():
    """the CSV of the step 2 numbers from the JSON files of the commands (--rate, --chunk, --compare, --est, --piece, --out)"""
    import csv
    rows = []
    for l in open(KW["rate"]):
        d = json.loads(l)
        for k in ("dgemm_gflops", "section_mul_gflops", "regrouped_gflops"): rows.append(dict(source="rate", case=f"threads {d['threads']}", quantity=k, value=d[k]["mean"], note=f"best {d[k]['best']:.4g} worst {d[k]['worst']:.4g}; n {d['n']} nc {d['nc']}"))
    c = json.load(open(KW["chunk"])); rows += [dict(source="chunk", case=f"nc {c['nc']} one thread", quantity=k, value=c[k], note="D 100 fields, P 288 Q 600") for k in ("t_fft", "t_matmul", "fft_over_matmul", "diff")]
    c = json.load(open(KW["compare"])); rows += [dict(source="compare", case="J 24 M 9 M2 21", quantity=k, value=c[k], note="whole section, one thread") for k in ("t_matmul", "t_fft", "fft_over_matmul", "err", "bound_allrows", "bound_blockrows")]
    c = json.load(open(KW["est"])); rows += [dict(source="estimate", case="D 100 a priori", quantity=k, value=c[k], note="from the fields' norms, mu 2u") for k in ("e_P_col", "err_weighted", "adds")]
    c = json.load(open(KW["piece"])); rows += [dict(source="piece", case="D 100 J 11 columns", quantity=k, value=c[k], note="logged norms, one thread, extended to the other powers by the largest per-column bound") for k in ("t_fft", "nc", "err_weighted_full", "adds_to_a_and_bN")]
    with open(KW["out"], "w", newline="") as fh:
        w = csv.DictWriter(fh, ["source", "case", "quantity", "value", "note"], lineterminator="\n"); w.writeheader(); [w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r.items()}) for r in rows]
    print("wrote", KW["out"], len(rows), "rows"); return 0


def main():
    cmd = POS[0] if POS else ""
    if cmd == "estimate": return estimate()
    if cmd == "check": return check()
    if cmd == "chunk": return chunk()
    if cmd == "compare": return compare()
    if cmd == "piece": return piece()
    if cmd == "table": return table()
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main())
