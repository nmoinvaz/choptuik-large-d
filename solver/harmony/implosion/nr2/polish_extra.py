"""Polish, in my own discretization, the eigenvalues with Re < 0 that the comparison with implosion_nonradial_pair_l.csv
needs (l = 7..10 pairs; r^(5) pair A at l = 6). The start is the nearest float64 eigenvalue of my own D1 run
(N' = 151, js = 23) to the comparison value (accepted only within 1e-3); Newton then runs on my own matrices.
"""
import sys, os, json, time
import numpy as np
RAW_ROOT = os.environ.get('NR2_RAW', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', '..', 'choptuik-large-d-raw', 'AC75d-sprite3'))  # raw folder of the runs
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
TARGETS = {3: {7: [-0.1565292228424681 + 0.5736888403208261j], 8: [-0.3309719007247447 + 0.6581478152216565j],
               9: [-0.5059166349586587 + 0.7425430003282332j], 10: [-0.6811894225397191 + 0.8268995563171761j]},
           5: {6: [-0.02311485700212839 + 0.7598541947112148j],
               7: [-0.1867281651748814 + 0.8956521854163386j, -0.05708453897925260 + 0.2094141091106073j],
               8: [-0.3516623170170503 + 1.030811412535514j, -0.2074242079535098 + 0.2450110456565483j],
               9: [-0.5174305085500510 + 1.165689142630407j, -0.3596512754096999 + 0.2797313489940469j],
               10: [-0.6837392944046798 + 1.300430138939909j, -0.5131553523243020 + 0.3139516817550540j]}}


def job(args):
    n, ell, Np, js, targets = args
    import polish as pl, colloc as C
    A, B, M = pl.build_arb(n, ell, Np, js)
    w = C.eigenvalues(n, ell, 151, 23)
    out = []
    for z in targets:
        z0 = w[np.argmin(np.abs(w - z))]
        if abs(z0 - z) > 1e-3:
            out.append(dict(n=n, ell=ell, Np=Np, js=js, start=[z.real, z.imag], lost=True)); continue
        zf, v = pl.eigpair_float(n, ell, Np, js, z0)
        lam = pl.polish(A, B, M, zf, v, iters=3)
        out.append(dict(n=n, ell=ell, Np=Np, js=js, start=[z.real, z.imag], re=lam.real.str(35, radius=False), im=lam.imag.str(35, radius=False), dfloat=abs(complex(lam) - zf)))
    return out


if __name__ == '__main__':
    import multiprocessing as mpc
    jobs = [(n, ell, Np, js, tg) for n, d in TARGETS.items() for ell, tg in d.items() for (Np, js) in ((151, 23), (201, 31))]
    os.makedirs(os.path.join(RAW_ROOT, 'polish'), exist_ok=True)
    fn = os.path.join(RAW_ROOT, 'polish/polish_extra.jsonl')
    with mpc.get_context('spawn').Pool(3) as pool, open(fn, 'a') as fh:
        for res in pool.imap_unordered(job, jobs):
            for d in res: fh.write(json.dumps(d) + '\n')
            fh.flush(); print(res[0]['n'], res[0]['ell'], res[0]['Np'], len(res), flush=True)
