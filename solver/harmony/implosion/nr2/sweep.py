"""Raw eigenvalue runs of colloc.py: for each (n, l) a list of (N', js) runs; every finite eigenvalue with |lam| < 400
is stored.  One json line per run.  The convergence filter is in converge.py.
  sweep.py --n 3 --ells 1-10 --out DIR [--form full|irr] [--runs 151:23,201:31,...] [--procs 3] [--mutate=...]
"""
import sys, os, json, argparse, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')

DEFAULT_RUNS = '151:23,201:31,251:38,151:30,201:41,251:51,201:0,301:0'   # D1 xmax ~ 1.126, D2 xmax ~ 1.24, D0 xmax = 1 (js = 0)


def one(args):
    n, ell, Np, js, form, mutate = args
    import colloc as C
    t = time.time()
    w = C.eigenvalues(n, ell, Np, js, mutate, form=form)
    w = w[np.abs(w) < 400]
    xm = C.node_data(n, Np, js)[5]
    return dict(n=n, ell=ell, Np=Np, js=js, xmax=xm, form=form, mutate=mutate, secs=time.time() - t,
                lam=[[float(z.real), float(z.imag)] for z in w[np.argsort(-w.real)]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, required=True); ap.add_argument('--ells', default='1-10')
    ap.add_argument('--out', required=True); ap.add_argument('--form', default='full')
    ap.add_argument('--runs', default=DEFAULT_RUNS); ap.add_argument('--procs', type=int, default=3)
    ap.add_argument('--mutate', default='')
    a = ap.parse_args()
    lo, hi = (a.ells.split('-') + [a.ells])[:2] if '-' in a.ells else (a.ells, a.ells)
    ells = list(range(int(lo), int(hi) + 1))
    runs = [tuple(int(x) for x in r.split(':')) for r in a.runs.split(',')]
    jobs = [(a.n, l, Np, js, a.form, a.mutate) for l in ells for (Np, js) in runs]
    os.makedirs(a.out, exist_ok=True)
    fn = os.path.join(a.out, f'sweep_n{a.n}_{a.form}{"_" + a.mutate if a.mutate else ""}.jsonl')
    done = set()
    if os.path.exists(fn):
        for line in open(fn):
            d = json.loads(line); done.add((d['n'], d['ell'], d['Np'], d['js'], d['form'], d['mutate']))
    jobs = [j for j in jobs if j not in done]
    print(f'{len(jobs)} jobs -> {fn}', flush=True)
    import multiprocessing as mpc
    ctx = mpc.get_context('spawn')
    with ctx.Pool(a.procs) as pool, open(fn, 'a') as fh:
        for d in pool.imap_unordered(one, jobs):
            fh.write(json.dumps(d) + '\n'); fh.flush()
            print(f"n {d['n']} l {d['ell']} N' {d['Np']} js {d['js']} xmax {d['xmax']:.4f} {d['secs']:.1f}s  {len(d['lam'])} eigenvalues", flush=True)


if __name__ == '__main__':
    main()
