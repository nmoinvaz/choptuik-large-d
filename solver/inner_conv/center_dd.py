"""center_dd.py OUT.json JMAX MMAX STATE...: the coefficients D_(j,mu) of y = p - m in xi^(2j+1), gauge c(center) = 1, from form S states (mpmath, 40 digits).
The states' clock has c = c0(tau) at the center: -t' = e^(-tau) g(tau), g - g' = c0, tau' = tau - ln g, x' = x / g; p and m do not change."""
import json, os, sys
os.environ.update(HP_EXACT_RECIP="1", HP_EXACT_DMAT="1", HP_HORIZON_RELAXED="1", OPENBLAS_NUM_THREADS="1")
import numpy as np, mpmath as mp
from hpkernel.driver import make_solver
from octo_corrector import load_o
import form_s as fs
out, jmax, mmax = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); mp.mp.dps = 45; res = json.load(open(out)) if os.path.exists(out) else {}
for path in sys.argv[4:]:
    z8, meta = load_o(path); M, nodes, D, kc = int(meta["M"]), [float(x) for x in meta["nodes"]], mp.mpf(meta["D_str"]), int(meta["kc"]); n = D - 2
    Delta = mp.fsum(mp.mpf(float(q[-1])) for q in z8); w = 2 * mp.pi / Delta; c0 = [mp.fsum(mp.mpf(float(q[M + i])) for q in z8) for i in range(M)]
    zh, zl = (np.ascontiguousarray(v) for v in fs.form_a_dd(z8, meta)); s = make_solver(float(D), M, nodes=nodes, kt=int(meta.get("kt", 36)), kc=kc, ks=int(meta["ks"]), threads=1, kfreeze=meta.get("kfreeze"), horizon_alpha=0)
    h, l = s.series(zh, zl, 0, True); h, l = np.asarray(h).reshape(-1, 4, M), np.asarray(l).reshape(-1, 4, M); sig = mp.mpf(float(s.series_scale(0)))
    E = lambda k: mp.expjpi(mp.mpf(k) / M); root = [E(k) for k in range(2 * M)]            # e^(i pi k / M)
    ck = {k: mp.fsum(c0[i] * mp.conj(root[k * i % (2 * M)]) for i in range(M)) / M for k in range(-M + 2, M, 2)}      # even harmonics, period pi
    gk = {k: v / (1 - 1j * k * w) for k, v in ck.items()}; N = 3 * M; th = [mp.pi * i / N for i in range(N)]           # half a period
    ex = [[mp.expj(k * t) for k in range(-M + 1, M)] for t in th]; at = lambda f, i: mp.fsum(v * ex[i][k + M - 1] for k, v in f.items())
    g = [mp.re(at(gk, i)) for i in range(N)]; dg = [mp.re(at({k: 1j * k * v for k, v in gk.items()}, i)) for i in range(N)]
    lam = [w * mp.log(v) for v in g]; wt = [(1 - w * b / a) / N for a, b in zip(g, dg)]; ker = {m: [mp.expj(-m * (t - q)) * v for t, q, v in zip(th, lam, wt)] for m in range(1, mmax + 1, 2)}; rows = []
    for j in range(jmax + 1):
        k = 2 * j + 1; y = [mp.mpf(float(h[k, 0, i])) + mp.mpf(float(l[k, 0, i])) - mp.mpf(float(h[k, 1, i])) - mp.mpf(float(l[k, 1, i])) for i in range(M)]
        yk = {m: mp.fsum(y[i] * mp.conj(root[m * i % (2 * M)]) for i in range(M)) / M for m in range(-M + 1, M, 2)}; sc = (mp.sqrt(n) / sig) ** k
        f = [mp.re(at(yk, i)) * g[i] ** k for i in range(N)]; rows.append([sc * mp.fsum(a * b for a, b in zip(ker[m], f)) for m in ker])
    ph = rows[0][0] / abs(rows[0][0]) * 1j; rot = [ph ** -m for m in ker]; rows = [[a * b for a, b in zip(r, rot)] for r in rows]      # D_01 = -i |D_01|
    key = os.path.basename(os.path.dirname(path)) + "/" + os.path.basename(path)[:-4]; res[key] = dict(D=str(D), Delta=mp.nstr(Delta, 40), omega=mp.nstr(w, 40), harmonics=list(ker), coef=[[[mp.nstr(mp.re(v), 40), mp.nstr(mp.im(v), 40)] for v in r] for r in rows])
    print(key, "M", M, "D", D, "Delta", mp.nstr(Delta, 14), "A", mp.nstr(abs(rows[0][0]), 10), "ratios", [mp.nstr(abs(v / rows[0][0]), 3) for v in rows[0][1:7]], "radius", mp.nstr((abs(rows[jmax // 2][0]) / abs(rows[jmax][0])) ** (mp.mpf(1) / (jmax - jmax // 2)), 4), flush=True)
json.dump(res, open(out, "w"))
