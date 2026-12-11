"""Polish every consistent candidate (Re > 0, |Im| < imax) of the float runs, and the two exact l = 1 modes, in arb at
several (N', js).  One json line per (n, l, N', js, candidate).  Jobs are split over processes (spawn).
  polish_all.py --n 3 --raw $NR2_RAW/main --out $NR2_RAW/polish --procs 3 [--runs 101:15,151:23,...]
"""
import sys, os, json, argparse, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
RUNS = '101:15,151:23,201:31,151:30,201:41'


def candidates(n, rawdir, imax, tol=1e-5, rmin=0.0):
    import converge as cv
    runs = cv.load(os.path.join(rawdir, f'sweep_n{n}_full.jsonl'))
    out = {}
    for (nn, ell), rs in sorted(runs.items()):
        rs = [r for r in rs if r['js'] > 0]
        ref = [r for r in rs if (r['Np'], r['js']) == (201, 31)][0]
        zr = np.array([complex(*x) for x in ref['lam']])
        cand = []
        for z in zr[(zr.real > rmin) & (np.abs(zr.imag) < imax)]:
            ds = [np.min(np.abs(np.array([complex(*x) for x in r['lam']]) - z)) for r in rs]
            if max(ds) < tol:
                cand.append(z)
        out[ell] = cand
    return out


def job(args):
    n, ell, Np, js, cands, mutate = args
    import polish as pl
    import mpmath as mp
    res = []
    A, B, M = pl.build_arb(n, ell, Np, js, mutate)
    for z0 in cands:
        t = time.time()
        zf, v = pl.eigpair_float(n, ell, Np, js, z0, mutate)
        if abs(zf - z0) > 1e-3:
            res.append(dict(n=n, ell=ell, Np=Np, js=js, start=[z0.real, z0.imag], lost=True)); continue
        lam = pl.polish(A, B, M, zf, v, iters=3)
        res.append(dict(n=n, ell=ell, Np=Np, js=js, start=[z0.real, z0.imag], re=lam.real.str(35, radius=False),
                        im=lam.imag.str(35, radius=False), dfloat=abs(complex(lam) - zf), secs=time.time() - t))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, required=True); ap.add_argument('--raw', required=True)
    ap.add_argument('--out', required=True); ap.add_argument('--procs', type=int, default=3)
    ap.add_argument('--imax', type=float, default=50.0); ap.add_argument('--runs', default=RUNS)
    ap.add_argument('--mutate', default='')
    ap.add_argument('--ells', default='1-10')
    a = ap.parse_args()
    lo, hi = a.ells.split('-') if '-' in a.ells else (a.ells, a.ells)
    cand = candidates(a.n, a.raw, a.imax)
    import colloc as C
    q = float(C.profile(a.n).q)
    cand.setdefault(1, [])
    cand[1] = cand[1] + [complex(q - 1, 0)]                       # the boost mode (the translation is already in the list)
    runs = [tuple(int(x) for x in r.split(':')) for r in a.runs.split(',')]
    jobs = [(a.n, l, Np, js, cand[l], a.mutate) for l in range(int(lo), int(hi) + 1) if cand.get(l) for (Np, js) in runs]
    jobs.sort(key=lambda j: -j[2])
    os.makedirs(a.out, exist_ok=True)
    fn = os.path.join(a.out, f'polish_n{a.n}{"_" + a.mutate if a.mutate else ""}.jsonl')
    print(f'{len(jobs)} jobs, {sum(len(j[4]) for j in jobs)} polishes -> {fn}', flush=True)
    import multiprocessing as mpc
    ctx = mpc.get_context('spawn')
    with ctx.Pool(a.procs) as pool, open(fn, 'a') as fh:
        for res in pool.imap_unordered(job, jobs):
            for d in res:
                fh.write(json.dumps(d) + '\n')
            fh.flush()
            if res:
                d = res[0]
                print(f"n {d['n']} l {d['ell']} N' {d['Np']} js {d['js']}: {len(res)} polished", flush=True)


if __name__ == '__main__':
    main()
