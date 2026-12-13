"""alpha_max at complex D on a circle in u = 1/D that does not enclose the origin: u_j = c + r e^{-2 pi i j / M},
r < c, so Re u > 0 (Re D > 0) at every node and the outward integration is the real-axis one of sweep_circle.py (path
lift h = 0.5 as in sweep_path.py; nodes have |arg D| <= asin(r/c)). For the Taylor coefficients of alpha_max about u = c
(sing.cauchy with a center). f(conj u) = conj f(u), so j = 0..M/2.

Usage: sweep_cnode.py prec c r M out j_lo:j_hi [N [h [xmfac [seed [step]]]]]
Each node: planted alpha = 2 at z = 2D/(D-2) (exact), then the stationary point of alpha over ln z, started from the
previous node's (z, A, alpha) (the first from the leading 1/D terms, or the record of `seed` with the same j).
Appends one JSON line per node: j, M, c, r, u and D (50 digits), alpha, z, A, d2, planted_rel, secs.
"""
import sys, json, time, math
import flint
from flint import arb, acb
import sp_bvp2 as B
import sweep_path as SP
from sweep_circle import alpha_of_z_c, alpha_max_c

if __name__ == '__main__':
    prec = int(sys.argv[1]); flint.ctx.prec = prec
    cs, rs = sys.argv[2], sys.argv[3]
    c, r = arb(cs), arb(rs)
    M = int(sys.argv[4]); out = sys.argv[5]
    j_lo, j_hi = (int(t) for t in sys.argv[6].split(':'))
    N = int(sys.argv[7]) if len(sys.argv) > 7 else 40
    h = float(sys.argv[8]) if len(sys.argv) > 8 else 0.5
    xmfac = float(sys.argv[9]) if len(sys.argv) > 9 else 1.0
    seed = sys.argv[10] if len(sys.argv) > 10 and sys.argv[10] != '-' else None
    step = int(sys.argv[11]) if len(sys.argv) > 11 else 1   # 2 with M doubled: only the new (odd) nodes of a finer circle
    digits = prec*0.30103
    js = range(j_lo, j_hi + 1, step) if j_lo <= j_hi else range(j_lo, j_hi - 1, -step)
    prev = None
    seed_rec = None
    if seed:
        recs = [json.loads(l) for l in open(seed)]
        seed_rec = next(rr for rr in recs if rr['j'] == j_lo and rr['c'] == cs and rr['r'] == rs)
    hh = arb(2)**(-prec//2)
    for j in js:
        t0 = time.time()
        u = c + r*acb(0, -2*arb.pi()*j/M).exp()
        D = 1/u
        zc = 2*D/(D - 2)
        P, X, xm = SP.make_problem(D, prec, N, h, xmfac, digits, 1, zc)
        tol = arb(2)**(-prec + 20)
        A0 = SP.planted_A(P, D, zc, prec)
        ap, Ap = alpha_of_z_c(P, zc, A0, acb(2), tol)
        rel = abs(ap - 2)
        if prev is None:
            if seed_rec is not None:
                z0 = acb(arb(seed_rec['z_re']), arb(seed_rec['z_im'])); al0 = acb(arb(seed_rec['alpha_re']), arb(seed_rec['alpha_im']))
            else:
                z0 = 4 + (arb(41)/2 - 6*arb(2).log())/D; al0 = 2 + 1/(2*D) + arb(11)/(16*D*D)
            A1 = P.A_guess(z0, al0)
            So1, _ = P.out(z0, al0)
            for _ in range(60):
                Si, _ = P.inn(A1, al0); Sj, _ = P.inn(A1 + hh, al0)
                dA = -(So1 - Si)/(-(Sj - Si)/hh)
                if abs(dA) > abs(A1)/5: dA = dA*abs(A1)/5/abs(dA)
                A1 = B.mid(A1 + dA)
                if abs(dA) < arb(2)**(-prec//2): break
            prev = (z0, A1, al0)
        am, zs, As, d2 = alpha_max_c(P, *prev, tol)
        prev = (zs, As, am)
        rec = dict(j=j, M=M, c=cs, r=rs, prec=prec, N=N, path_h=h, xmfac=xmfac, X='%.2f' % X, xm='%.4f' % xm,
                   u_re=u.real.str(50, radius=False), u_im=u.imag.str(50, radius=False),
                   D_re=D.real.str(50, radius=False), D_im=D.imag.str(50, radius=False),
                   alpha_re=am.real.str(50, radius=False), alpha_im=am.imag.str(50, radius=False),
                   z_re=zs.real.str(30, radius=False), z_im=zs.imag.str(30, radius=False),
                   A_re=As.real.str(20, radius=False), A_im=As.imag.str(20, radius=False),
                   d2_re=d2.real.str(12, radius=False), d2_im=d2.imag.str(12, radius=False),
                   planted_rel=rel.str(4, radius=False), secs=round(time.time() - t0, 1))
        print(json.dumps(rec), flush=True)
        with open(out, 'a') as fh:
            fh.write(json.dumps(rec) + '\n')
