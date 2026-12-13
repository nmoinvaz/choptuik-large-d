"""alpha_max(D) for a list of D, by continuation in D from the first entry (sp_bvp2.py).
Each D: planted alpha = 2 check (S(0) = 4/(D-2)), then the maximum of alpha over z.
X is chosen so that the inward error suppression e^{-(f(X)-f(xm))} beats the target digits,
f(x) = x^2/2 - (D+2-2 alpha) ln x, with xm = max(2, xmfac sqrt(D)). Appends to sweep_D.jsonl.
Usage: sweep_D.py prec D1,D2,... [out [xpad [xmfac [nl [N]]]]]  (N = Taylor order, default 28).
nl = 0 (default) drops the quadratic term of the inward start data (sp_bvp2.Prob.inn); nl = 1 is the pilot's
and fails the Newton step for D >~ 150.
xmfac = 1 (default) matches at the turning point x^2 = D; xmfac < 1 moves the match inward, at the price of
rounding errors amplified by e^{f(xm)-f(sqrt D)} on the way in, and is the check that the match does not
matter (D 4 to 500 at xmfac 1 and 0.9 agree to 9.2e-36 at 130 bits)."""
import sys, json, time, math
import flint
from flint import arb
import sp_bvp2 as B

prec = int(sys.argv[1]); flint.ctx.prec = prec
Ds = [float(d) for d in sys.argv[2].split(',')]
out = sys.argv[3] if len(sys.argv) > 3 else 'sweep_D.jsonl'
xpad = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
xmfac = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
nl = int(sys.argv[6]) if len(sys.argv) > 6 else 0
N = int(sys.argv[7]) if len(sys.argv) > 7 else 28
digits = prec*0.30103
zprev = None
for D in Ds:
    t0 = time.time()
    xm = max(2.0, xmfac*math.sqrt(D))
    f = lambda x: x*x/2 - (D + 2 - 4.4)*math.log(x)
    X = xm + 1
    while f(X) - f(xm) < (digits + 6)*math.log(10):
        X += 0.25
    X += xpad
    Ds_ = repr(D) if D != int(D) else str(int(D))
    P = B.Prob(Ds_, '%.2f' % X, '%.4f' % xm, N)
    P.nl = nl
    tol = arb(2)**(-prec + 20)
    Dv = arb(Ds_)
    zc = 2*Dv/(Dv - 2)
    # planted truth: alpha(z) at the canonical z = 2D/(D-2) must be exactly 2
    ap, Ap = B.alpha_of_z(P, zc, P.A_guess(zc, arb('2.001')), arb('2.001'), tol)
    rel = abs(ap - 2)
    if zprev is None:
        z0 = 4 + (arb(41)/2 - 6*arb(2).log())/Dv
    else:
        z0 = zprev
    al0 = 2 + 1/(2*Dv) + arb(11)/(16*Dv*Dv)
    am, zs, As, d2 = B.alpha_max(P, z0, P.A_guess(z0, al0), al0, tol, verbose=False)
    zprev = zs
    rec = dict(D=Ds_, prec=prec, X='%.2f' % X, xm='%.4f' % xm, N=N, xmfac=xmfac, nl=nl, alpha_max=am.str(max(50, int(digits) + 3), radius=False),
               z=zs.str(30, radius=False), planted_rel=rel.str(4, radius=False), secs=round(time.time() - t0, 1))
    print(json.dumps(rec), flush=True)
    with open(out, 'a') as fh:
        fh.write(json.dumps(rec) + '\n')
