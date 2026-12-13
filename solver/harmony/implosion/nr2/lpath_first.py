"""Check of the real-L paths of lpath.py against the first implementation's E_l(lam) with a real L (euler_nonradial_E.Polar,
Lreal), which shares with nr2 the profile r^(n)(7/5), its sonic-point series (shoot_mp.manifold) and the choice of unknowns (radial
velocity, gradient part of the velocity, sound speed), nothing else.  Read the first implementation only through its public classes.
  lpath_first.py root --L 0.3 --lam 0.7774983   secant root of E near lam (real axis), with the E values at lam +- h
  lpath_first.py scan --L 0.3 --lo 0.770 --hi 0.790 --step 0.0025    sign of E on a grid
  lpath_first.py spectrum --Ls 0.01,0.05,... [--lo -0.3 --hi 1.1 --step 0.01]   all real zeros of E in [lo, hi] at each L
  lpath_first.py follow --start 0.7188230980035892 --L0 2 --L1 0.01 --dL 0.02 [--out FILE]   E's own root continued in L
  lpath_first.py paths --file PATHFILE.jsonl --out FILE   E's root nearest each polished nr2 value of a path file (L >= 0.01)
The first code's centre series divides by L (A(0) = 1 normalisation: B(0) = (s0 + 2)/L), so L = 0 cannot be run; L = 1e-5 works.
"""
import os, sys, json, argparse, time
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
HERE = os.path.dirname(os.path.abspath(__file__))
IMPL = os.path.dirname(HERE)
sys.path.insert(0, IMPL)
sys.path.insert(0, os.path.join(IMPL, '..', 'nlw'))
from flint import arb, acb, ctx
import euler_radial_E as E0
import euler_nonradial_E as NE
import euler_nonradial_checks as NC


def setup(n=3, K=60, prec=240, mutate=''):
    ns = argparse.Namespace(n=n, K=K, prec=prec, xi_m='0.5', xi_c='0.2', delta='0.04', frac=0.2, S0_guess='auto')
    return NC.make(ns, mutate)


def Efun(S, L, mutate=''):
    R = NE.Polar(S, 1, mutate, Lreal=arb(str(L)))
    return R, (lambda x: R.E(acb(arb(x))).real.mid())


def secant(f, x0, h='1e-4', steps=30, tol='1e-28'):
    x0 = arb(x0); x1 = x0 + arb(h)
    f0, f1 = f(x0), f(x1)
    for _ in range(steps):
        x2 = (x1 - f1 * (x1 - x0) / (f1 - f0)).mid()
        x0, f0 = x1, f1
        x1 = x2; f1 = f(x1)
        if abs(x1 - x0) < arb(tol):
            break
    return x1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['root', 'scan', 'spectrum', 'follow', 'paths'])
    ap.add_argument('rawdir', nargs='?', default='')
    ap.add_argument('--L', default='0.3'); ap.add_argument('--lam', default='0.7774983')
    ap.add_argument('--lo', default='0.77'); ap.add_argument('--hi', default='0.79'); ap.add_argument('--step', default='0.0025')
    ap.add_argument('--mutate', default=''); ap.add_argument('--K', type=int, default=60); ap.add_argument('--prec', type=int, default=240)
    ap.add_argument('--n', type=int, default=3)
    a = ap.parse_args()
    t0 = time.time()
    M, S = setup(a.n, a.K, a.prec, a.mutate)
    print(f'setup {time.time() - t0:.1f} s', flush=True)
    if a.cmd == 'root':
        R, f = Efun(S, a.L, a.mutate)
        t = time.time(); e0 = f(arb(a.lam)); print(f'E({a.lam}) = {e0.str(8)}  ({time.time() - t:.1f} s per evaluation)', flush=True)
        x = secant(f, a.lam)
        print(json.dumps(dict(L=a.L, start=a.lam, root=x.str(25, radius=False), dx=float(abs(x - arb(a.lam)).mid()))), flush=True)
    elif a.cmd == 'scan':
        R, f = Efun(S, a.L, a.mutate)
        lo, hi, st = float(a.lo), float(a.hi), float(a.step)
        k = int(round((hi - lo) / st))
        prev = None
        for i in range(k + 1):
            x = lo + i * st
            e = f(arb(repr(x)))
            s = '+' if e > 0 else '-'
            print(f'L {a.L} lam {x:.5f} E = {e.str(6)} {s}' + ('   <- sign change' if prev and s != prev else ''), flush=True)
            prev = s


def zeros_on_axis(f, lo, hi, step):
    """real zeros of the real function f(arb) by sign changes on a grid, refined by bisection then secant"""
    k = int(round((hi - lo) / step))
    xs = [lo + i * step for i in range(k + 1)]
    vs = [f(arb(repr(x))) for x in xs]
    out = []
    for i in range(k):
        if (vs[i] > 0) != (vs[i + 1] > 0):
            a_, b_, fa, fb = xs[i], xs[i + 1], vs[i], vs[i + 1]
            for _ in range(8):
                m_ = 0.5 * (a_ + b_); fm = f(arb(repr(m_)))
                if (fm > 0) == (fa > 0):
                    a_, fa = m_, fm
                else:
                    b_, fb = m_, fm
            r = secant(f, repr(0.5 * (a_ + b_)), h='1e-6', steps=12)
            out.append(r)
    return out, vs


def cmd_extra(a):
    M, S = setup(a.n, a.K, a.prec, a.mutate)
    if a.cmd == 'spectrum':
        for Ls in a.Ls.split(','):
            R, f = Efun(S, Ls, a.mutate)
            t = time.time()
            z, vs = zeros_on_axis(f, float(a.lo), float(a.hi), float(a.step))
            print(json.dumps(dict(L=Ls, zeros=[x.str(14, radius=False) for x in z], grid=f'{a.lo}:{a.hi}:{a.step}', secs=round(time.time() - t, 1))), flush=True)
    elif a.cmd == 'paths':
        # E's root nearest to each polished nr2 value of a path file (L >= 0.01): the two independent computations compared
        fh = open(a.out, 'a') if a.out else None
        for line in open(a.file):
            d = json.loads(line)
            if d['L'] < 0.0099 or 'lam' not in d:
                continue
            Ls = repr(d['L'])
            R, f = Efun(S, Ls, a.mutate)
            r = secant(f, d['lam'][:22], h='1e-7', steps=20, tol='1e-24')
            diff = abs(r - arb(d['lam']))
            rec = dict(L=d['L'], nr2=d['lam'][:26], first=r.str(26, radius=False), diff=float(diff.mid()))
            print(json.dumps(rec), flush=True)
            if fh:
                fh.write(json.dumps(rec) + '\n'); fh.flush()
    else:
        L0, L1, dL = float(a.L0), float(a.L1), float(a.dL)
        n = int(round(abs(L1 - L0) / dL))
        hist = []
        lam = arb(a.start)
        fh = open(a.out, 'a') if a.out else None
        for i in range(n + 1):
            L = L0 + (L1 - L0) * i / n
            Ls = repr(round(L, 10))
            R, f = Efun(S, Ls, a.mutate)
            if len(hist) >= 2:
                (La, xa), (Lb, xb) = hist[-2], hist[-1]
                x0 = xb + (xb - xa) * (L - Lb) / (Lb - La)
            else:
                x0 = float(lam)
            r = secant(f, repr(x0), h='1e-6', steps=20, tol='1e-24')
            hist.append((L, float(r)))
            line = json.dumps(dict(L=round(L, 10), lam=r.str(26, radius=False), predictor_miss=abs(float(r) - x0)))
            print(line, flush=True)
            if fh:
                fh.write(line + '\n'); fh.flush()


if __name__ == '__main__':
    import sys as _s
    if _s.argv[1] in ('spectrum', 'follow', 'paths'):
        ap2 = argparse.ArgumentParser()
        ap2.add_argument('cmd'); ap2.add_argument('--Ls', default='0.3'); ap2.add_argument('--lo', default='-0.3'); ap2.add_argument('--hi', default='1.1')
        ap2.add_argument('--step', default='0.01'); ap2.add_argument('--mutate', default=''); ap2.add_argument('--K', type=int, default=60)
        ap2.add_argument('--prec', type=int, default=240); ap2.add_argument('--n', type=int, default=3)
        ap2.add_argument('--start', default='0.7188230980035892'); ap2.add_argument('--L0', default='2'); ap2.add_argument('--L1', default='0.01')
        ap2.add_argument('--dL', default='0.02'); ap2.add_argument('--out', default=''); ap2.add_argument('--file', default='')
        cmd_extra(ap2.parse_args())
    else:
        main()
