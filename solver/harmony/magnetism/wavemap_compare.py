"""Summed 1/d series against the Frobenius spectrum (wavemap_spectrum.py) and against published values.

  wavemap_compare.py --specA spec_A.json --specB spec_B.json --hierA 'hier_A_b{b}_{f}.json' --hierB 'hier_B_b{b}_{f}.json' [--mutate=lam1|lam2|coef]

For each tracked branch b = 1..4 (the b-th stable root nearest 0) and each form f (eps: S_K = sum lam_k d^-k;
delta: S_K = sum mu_k (d-2)^-k) and each d of the spectrum files:
  diff = S_K(d) - lam_F(d), lam_F = run B, sigma_F = |run A - run B|, rho = |c_K / c_(K-1)| (last ratio), x = rho / d (or rho / (d-2)).
  Pass (R1/R4) when x < 0.6:   |diff| <= 2 |c_K| e^K (x/(1-x)) ... i.e. twice the geometric tail estimate of the first omitted term,  + 3 sigma_F.
  Not scored when x >= 0.6 (reported; 'partial' sums only).
Published: Biernat-Bizon Table 1 (arXiv 1409.8214), d = 3..8, n = 1..4, 6 decimals (read through a text extraction of the ar5iv page, not checked
against the PDF): compared at |diff| < 1e-6 (one unit of the last printed place) where the series is scored.
Two-run agreement of the lam_k (sets A and B, different N and dps): minimum agreeing digits over k = 0..K.
Rules: every (branch, form) must have at least one scored d, and the two hierarchy runs must agree to >= 100 digits.
Controls: --mutate=lam1 multiplies lam_1 by 1.01, lam2 multiplies lam_2 by 1.01, coef uses hierarchy files made with `--mutate=coef` (pass them as --hierA/--hierB).
"""
import sys, os, json, argparse
import mpmath as mp

# Biernat-Bizon (2015) Table 1, wave maps, d -> [n = 1..4] (as extracted; the d = 3..8 columns)
BB = {3: ['-0.542466', '-2.000000', '-3.398381', '-4.765079'], 4: ['-0.563612', '-2.109131', '-3.603718', '-5.061116'],
      5: ['-0.572315', '-2.163011', '-3.711951', '-5.216059'], 6: ['-0.577089', '-2.195673', '-3.780281', '-5.306294'],
      7: ['-0.580109', '-2.217711', '-3.827722', '-5.354120'], 8: ['-0.582193', '-2.233621', '-3.862716', '-5.367078']}


def stable(rec, n):
    mp.mp.dps = 80
    rs = sorted([mp.mpf(x['lam']) for x in rec['roots'] if mp.mpf(x['lam']) < 0], reverse=True)
    return rs[:n]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--specA', required=True); ap.add_argument('--specB', required=True)
    ap.add_argument('--hierA', required=True); ap.add_argument('--hierB', required=True)
    ap.add_argument('--mutate', default=''); ap.add_argument('--branches', default='1,2,3,4')
    ap.add_argument('--tol-pub', default='1e-6')
    a = ap.parse_args()
    mut = a.mutate.replace('--mutate=', '')
    mp.mp.dps = 80
    SA = json.load(open(a.specA)); SB = json.load(open(a.specB))
    ok = True
    scored = 0; failed = 0
    for b in [int(x) for x in a.branches.split(',')]:
        # agreement of the two hierarchy runs
        digs = {}
        for f in ('eps', 'delta'):
            ha = json.load(open(a.hierA.format(b=b, f=f))); hb = json.load(open(a.hierB.format(b=b, f=f)))
            mp.mp.dps = min(ha['dps'], hb['dps']) - 60            # the digits stored by the lower-precision run
            ca = [mp.mpf(x) for x in ha['lam']]; cb = [mp.mpf(x) for x in hb['lam']]
            n = min(len(ca), len(cb))
            dd = [(-mp.log10(abs(ca[k] - cb[k]) / abs(cb[k]))) if ca[k] != cb[k] and cb[k] != 0 else mp.inf for k in range(n)]
            digs[f] = min(dd)
            mp.mp.dps = 80
        if min(digs['eps'], digs['delta']) < 100:
            ok = False
            print('FAILED: the two hierarchy runs agree to less than 100 digits')
        print('branch %d: lam_0 = %s | two hierarchy runs (N %d/%d, dps %d/%d) agree to >= %s digits (eps) / %s (delta) over k = 0..%d (compared at the stored digits of the shorter run)' % (
            b, mp.nstr(mp.mpf(hb['lam'][0]), 25), ha['N'], hb['N'], ha['dps'], hb['dps'], mp.nstr(digs['eps'], 5), mp.nstr(digs['delta'], 5), n - 1))
        for f in ('eps', 'delta'):
            hb = json.load(open(a.hierB.format(b=b, f=f)))
            c = [mp.mpf(x) for x in hb['lam']]
            if mut == 'lam1': c[1] *= mp.mpf('1.01')
            if mut == 'lam2': c[2] *= mp.mpf('1.01')
            K = len(c) - 1
            rho = abs(c[K] / c[K - 1])
            print('  %s-form, K = %d, last ratio rho = %s' % (f, K, mp.nstr(rho, 6)))
            nsc0 = scored
            for ra, rb in zip(SA, SB):
                d = mp.mpf(rb['d'])
                lamF = stable(rb, b)[b - 1]; lamA = stable(ra, b)[b - 1]
                sig = abs(lamF - lamA)
                e = 1 / d if f == 'eps' else 1 / (d - 2)
                S = mp.fsum(c[k] * e**k for k in range(K + 1))
                diff = S - lamF
                x = rho * abs(e)
                line = '    d = %-5s lam_F = %-22s S_K = %-22s diff = %-10s x = %-6s' % (rb['d'], mp.nstr(lamF, 15), mp.nstr(S, 15), mp.nstr(diff, 3), mp.nstr(x, 3))
                if x < mp.mpf('0.6'):
                    tail = 2 * abs(c[K]) * abs(e)**K * x / (1 - x)
                    bound = tail + 3 * sig
                    good = abs(diff) <= bound
                    scored += 1; failed += (not good)
                    ok &= good
                    line += 'bound %-9s %s' % (mp.nstr(bound, 3), 'ok' if good else 'FAILED')
                    if f == 'eps' and (mp.mpf(rb['d']) == mp.nint(mp.mpf(rb['d'])) and int(mp.nint(mp.mpf(rb['d']))) in BB) and not mut:
                        pub = mp.mpf(BB[int(mp.nint(mp.mpf(rb['d'])))][b - 1])
                        gp = abs(S - pub) < mp.mpf(a.tol_pub)
                        line += ' | BB %s |S - pub| = %s %s' % (BB[int(mp.nint(mp.mpf(rb['d'])))][b - 1], mp.nstr(abs(S - pub), 3), 'ok' if gp else 'FAILED')
                        ok &= gp
                else:
                    line += 'not scored (x >= 0.6)'
                    if f == 'eps' and (mp.mpf(rb['d']) == mp.nint(mp.mpf(rb['d'])) and int(mp.nint(mp.mpf(rb['d']))) in BB) and not mut:
                        pub = mp.mpf(BB[int(mp.nint(mp.mpf(rb['d'])))][b - 1])
                        line += ' | BB %s |lam_F - pub| = %s' % (BB[int(mp.nint(mp.mpf(rb['d'])))][b - 1], mp.nstr(abs(lamF - pub), 3))
                print(line)
            if scored == nsc0:
                ok = False
                print('    FAILED: nothing scored for branch %d, %s-form' % (b, f))
    print('scored %d (series, d) pairs, failed %d' % (scored, failed))
    print('COMPARISON', 'PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
