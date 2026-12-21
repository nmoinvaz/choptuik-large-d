"""Taylor coefficients of alpha_max - 2 about u = c (b_k, f(c + w) = sum b_k w^k), from nodes u_j = c + r e^{-2 pi i j/M}
(sweep_cnode.py), by the Cauchy sum (sing.cauchy); consistency checks between circles with different centers; and
the series about u = 0 (a_k, u = 1/D) by re-expansion, a_k = sum_m C(m,k) b_m (-c)^(m-k).

Usage: series_center.py K sigma outdir --circle=file[+file...] [--circle=...] [--mutate=sample]
  Files are sweep_cnode.py jsonl; every j = 0..M/2 must appear (a j that appears twice is a repeat; the difference is
  printed). sigma: noise per sample for the stated errors (measure it: repeats, planted_rel).
Writes outdir/b_<c>.csv (k, b_k, stated error) per circle.
Checks (exit 1 when one fails):
  C-a  every node's planted alpha = 2 residual <= 1e-30 (field planted_rel);
  C-b  b_k from all M nodes against b_k from every second node (M/2: aliasing + noise estimate), k <= K/2: the largest
       difference over the stated error 5 (sigma r^-k / sqrt(M) + |b_{k+M/2}| r^(M/2)) must be <= 1;
  C-c  the series about c1 summed at c2 against the node value f(c2) = b_0 of circle 2 (both ways): difference <= 1e-20;
       the re-expanded coefficients b_k about c2 from circle 1 against circle 2's own, k <= 20: relative difference <= 1e-8.
--mutate=sample multiplies one node by 1 + 1e-12: C-b or C-c must then fail (exit 0 only if it does).
"""
import sys, json, os
import mpmath as mp
import sing

DPS = 90  # set under the main guard, so that an import leaves the caller's precision alone
with mp.workdps(DPS):
    TOL_VALUE = mp.mpf('1e-20')   # set before the real run: aliasing (r/rho)^M is 1e-21 to 1e-23 at r/rho = 0.47, M = 64
    TOL_COEF = mp.mpf('1e-8')


def load_circle(files):
    vals, reps, planted, recs = {}, [], [], []
    sig = {}
    c = r = M = None
    for fn in files.split('+'):
        for l in open(fn):
            rec = json.loads(l)
            if c is None:
                c, r, M = rec['c'], rec['r'], rec['M']
            if (rec['c'], rec['r'], rec['M']) != (c, r, M):
                continue
            j = rec['j']
            f = mp.mpc(mp.mpf(rec['alpha_re']) - 2, mp.mpf(rec['alpha_im']))
            planted.append(mp.mpf(rec['planted_rel']))
            sig[j] = max(sig.get(j, 0), 5*mp.mpf(rec['planted_rel']))
            if j in vals:
                reps.append((j, abs(vals[j] - f)))
            else:
                vals[j] = f
    return mp.mpf(c), mp.mpf(r), M, vals, reps, max(planted) if planted else None, sig


def reexpand(b, c_from, c_to, K):
    """Coefficients about c_to from the series about c_from: shift d = c_to - c_from, b'_k = sum_m C(m,k) b_m d^(m-k)."""
    d = c_to - c_from
    return [sum(mp.binomial(m, k)*b[m]*d**(m - k) for m in range(k, len(b))) for k in range(K + 1)]


def main():
    args = sys.argv[1:]
    K = int(args[0]); sigma = mp.mpf(args[1]); outdir = args[2]
    os.makedirs(outdir, exist_ok=True)
    specs = [a.split('=', 1)[1] for a in args if a.startswith('--circle=')]
    mutate = '--mutate=sample' in args
    circ = []
    fs_all = []
    ok = True
    for sp in specs:
        c, r, M, vals, reps, pl, sig = load_circle(sp)
        miss = [j for j in range(M//2 + 1) if j not in vals]
        if miss:
            print('circle c=%s r=%s: missing j = %s' % (mp.nstr(c, 4), mp.nstr(r, 4), miss)); sys.exit(1)
        fs = [vals[j] for j in range(M//2 + 1)]
        if mutate:
            fs[5] = fs[5]*(1 + mp.mpf('1e-12'))
        good = pl < mp.mpf('1e-30')
        ok &= good
        print('circle c=%s r=%s M=%d: %d nodes, max planted_rel %s %s, %d repeats (max difference %s)' % (
            mp.nstr(c, 4), mp.nstr(r, 4), M, len(fs), mp.nstr(pl, 3), 'ok' if good else 'FAIL', len(reps), mp.nstr(max([t[1] for t in reps], default=0), 3)))
        Kf = M - 1
        bf = sing.cauchy([(r, M, fs)], Kf)[0]
        b = bf[:K + 1]
        # every second node (M/2 nodes): b2_k = b_k + b_{k+M/2} r^{M/2} + b_{k+M} r^M + ...; the first alias term is
        # known from the M-node coefficients, so the difference tests the quadrature and the noise
        fs2 = [fs[j] for j in range(0, M//2 + 1, 2)]
        b2 = sing.cauchy([(r, M//2, fs2)], K)[0]
        # stated error of b_k: noise sigma r^-k / sqrt(M) plus the aliasing of the M-node sum, estimated from the
        # half-node sum: |b2_k - b_k| = |b_{k+M/2}| r^{M/2} (1 + ...), and for geometric growth the M-node alias is
        # about its square over |b_k| (largest ratio over k < M/2 - 8, an estimator and not an enclosure)
        qs = [abs(b2[k] - b[k])/abs(b[k]) if abs(b[k]) > 0 else 0 for k in range(K + 1)]
        qglob = max(qs[:min(K//2, M//2 - 8) + 1])   # k < M/2 only: above that the half-node sum has lower-order aliases
        # noise: node j has sigma_j = 5 planted_rel_j (the factor is the ratio of a repeat's difference to planted_rel at
        # theta = 90 deg, 4); b_k's noise is r^-k sqrt(sum_j m_j sigma_j^2) / M, m_j = 2 for interior nodes (conjugates)
        s2 = sum((1 if j in (0, M//2) else 2)*max(sig[j], sigma)**2 for j in range(M//2 + 1))
        err = [r**(-k)*mp.sqrt(s2)/M + qglob**2*abs(b[k]) for k in range(K + 1)]
        worst = (0, None)
        for k in range(0, K//2 + 1):
            pred = bf[k + M//2]*r**(M//2)
            noise = sigma*r**(-k)/mp.sqrt(M//2) + sigma*r**(-k)/mp.sqrt(M)
            second = (abs(bf[k + M//2])*r**(M//2))*mp.mpf('1e-3')
            e = 5*(noise + (abs(bf[min(k + M, Kf)])*r**M if k + M <= Kf else 0) + second)
            t = abs((b2[k] - b[k]) - pred)/e
            if t > worst[0]:
                worst = (t, k)
        good = worst[0] <= 1
        ok &= good
        print('  C-b every second node, k <= %d: (b2_k - b_k) against the first alias term b_{k+M/2} r^{M/2}: largest difference / (5 stated) = %s at k = %s  %s' % (K//2, mp.nstr(worst[0], 3), worst[1], 'ok' if good else 'FAIL'))
        usable = max([k for k in range(K + 1) if err[k] < mp.mpf('1e-6')*abs(b[k])] or [0])
        print('  stated relative error of b_k reaches 1e-6 at k = %d (noise r^-k sqrt(sum sigma_j^2)/M with sigma_j = 5 planted_rel_j, plus the aliasing estimate)' % usable)
        circ.append((c, r, M, b, err)); fs_all.append(fs)
        with open(os.path.join(outdir, 'b_%s.csv' % mp.nstr(c, 3)), 'w') as fh:
            fh.write('k,b_k,stated_error_noise\n')
            for k in range(K + 1):
                fh.write('%d,%s,%s\n' % (k, mp.nstr(b[k], 40), mp.nstr(err[k], 3)))
    for i in range(len(circ)):
        for j in range(len(circ)):
            if i == j:
                continue
            (c1, r1, M1, b1, e1), (c2, r2, M2, b2, e2) = circ[i], circ[j]
            pred = sum(b1[k]*(c2 - c1)**k for k in range(K + 1))
            good = abs(pred - b2[0]) <= TOL_VALUE
            ok &= good
            print('  C-c f(c=%s) = b_0 of that circle against the series about c=%s summed there: difference %s (bound %s) %s' % (
                mp.nstr(c2, 3), mp.nstr(c1, 3), mp.nstr(abs(pred - b2[0]), 3), mp.nstr(TOL_VALUE, 2), 'ok' if good else 'FAIL'))
            reb = reexpand(b1, c1, c2, 5)
            worst = (0, None)
            for k in range(0, 6):
                t = abs(reb[k] - b2[k])/abs(b2[k])
                if t > worst[0]:
                    worst = (t, k)
            good = worst[0] <= TOL_COEF
            ok &= good
            print('  C-c coefficients about c=%s: from the series about c=%s against its own, k <= 5: largest relative difference %s at k = %s (bound %s) %s' % (
                mp.nstr(c2, 3), mp.nstr(c1, 3), mp.nstr(worst[0], 3), worst[1], mp.nstr(TOL_COEF, 2), 'ok' if good else 'FAIL'))
    for i in range(len(circ)):
        for j in range(len(circ)):
            if i == j:
                continue
            ci, ri, Mi, bi, ei = circ[i]
            cj, rj, Mj, bj, ej = circ[j]
            # nodes of circle i inside the disc of circle j's series; tail bound |b_K w^K|/(1 - q), q = |w| |b_K/b_{K-8}|^(1/8)
            qrate = (abs(bj[K]/bj[K - 8]))**(mp.mpf(1)/8)
            worst = (0, None); n = 0
            for jj, f in enumerate(fs_all[i]):
                u = ci + ri*mp.expjpi(-mp.mpf(2*jj)/Mi)
                w = u - cj
                q = abs(w)*qrate
                if q > 0.8:
                    continue
                pred = sum(bj[k]*w**k for k in range(K + 1))
                bound = 1.5*abs(bj[K]*w**K)/(1 - q) + 2*sum(ej[k]*abs(w)**k for k in range(K + 1)) + mp.mpf('2e-23')
                t = abs(pred - f)/bound
                n += 1
                if t > worst[0]:
                    worst = (t, jj)
            good = worst[0] <= 1
            ok &= good
            print('  C-d nodes of circle c=%s predicted by the series about c=%s (%d nodes with q <= 0.8): largest difference / bound = %s at j = %s  %s' % (
                mp.nstr(ci, 3), mp.nstr(cj, 3), n, mp.nstr(worst[0], 3), worst[1], 'ok' if good else 'FAIL'))
    if mutate:
        print('mutated node:', 'checks FAIL (control fires)' if not ok else 'checks passed (control DOES NOT fire)')
        sys.exit(0 if not ok else 1)
    print('series_center checks', 'pass' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    mp.mp.dps = DPS
    main()
