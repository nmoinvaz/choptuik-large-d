"""The 1/D coefficients a_k of Brownian alpha_max (u = 1/D) from nodes on a circle about u = c, with the truncation K of
the re-expansion chosen by an error budget, and the dyadic check a_k 2^(2k+3) (notes/HARMONY.md, dyadic_check.py).

    python3 series_reexpand.py c r M nodes.jsonl[+more.jsonl] out.csv [--kmax=10] [--sigma=1e-45] [--Kcap=110]
    python3 series_reexpand.py c r M nodes.jsonl out.csv --planted=sqrt|pair [--seed=1] [--shift=0] [--mutate=...]

nodes: sweep_cnode.py records of the circle u_j = c + r e^{-2 pi i j/M} (every j = 0..M/2 once; the 160-bit M = 64
nodes of series_center.py's circle are relabeled to M = 128 by hand). Taylor coefficients b_m about c by the Cauchy sum
(sing.cauchy, M nodes), then a_k(K) = sum_{m = k..K} C(m,k) b_m (-c)^(m-k), k = 0..kmax.

Error budget of a_k at truncation K (an estimate, not an enclosure):
  noise(K) = sum_{m <= K} err_m C(m,k) c^(m-k),  err_m = r^-m sqrt(sum_j w_j s_j^2)/M, s_j = max(5 planted_rel_j, sigma)
             (w_j = 1 for j = 0, M/2 and 2 else; the factor 5 is the ratio of a repeat's difference to planted_rel);
  alias(K) = sum_{m <= K} q^2 |b_m| C(m,k) c^(m-k),  q = max_k |b2_k - b_k| / |b_k| over k < min(K/2, M/2 - 8), b2 from
             every second node (as in analyze_center.py);
  trunc(K) = max(|C(K,k) b_K c^(K-k)|, |a_k(K) - a_k(K-5)|);
  e_k(K) = noise + alias + trunc, K* = argmin over k + 10 <= K <= Kcap with err_K <= 0.1 |b_K|.
The verdict per k: offset = |a_k 2^(2k+3) - nearest integer|; support if offset <= 2 e_k 2^(2k+3),
refuted if > 3 e_k 2^(2k+3) and 2^(2k+3) e_k <= 0.05, no test if 2^(2k+3) e_k > 0.05, else undecided.

--planted: the node values are replaced by a function with known Taylor coefficients about 0 (u/2 + 11/16 u^2 - u^3/4 +
u^4 (3 core + 2/(1 - u/0.9)), core a square root branch point at -0.056 (sqrt) or a conjugate pair at 0.095 e^(+-2.05 i)
(pair)), a_7 made the dyadic number nearest to it, plus Gaussian noise of the real nodes' s_j (read from their planted_rel);
the same functions then run; the exact a_k are compared. --shift=x moves the planted a_7 by x stated errors of the unshifted
run (computed by a first pass). --mutate=node multiplies one node by 1 + 1e-18, --mutate=geom re-expands about 1.01 c,
--mutate=shift is --shift=5; each mutation must make the planted check fail (exit 0 only then).
"""
import sys, json, csv, os, random
import mpmath as mp
import sing

mp.mp.dps = 110


def load_nodes(files, c, r, M):
    vals, rel = {}, {}
    for fn in files.split('+'):
        for l in open(fn):
            d = json.loads(l)
            if d['c'] != c or d['r'] != r or d['M'] != M:
                continue
            j = d['j']
            v = mp.mpc(mp.mpf(d['alpha_re']) - 2, mp.mpf(d['alpha_im']))
            p = mp.mpf(d['planted_rel'])
            if j in vals and rel[j] <= p:
                continue
            vals[j], rel[j] = v, p
    return vals, rel


def node_u(c, r, M, j):
    return c + r*mp.expjpi(-mp.mpf(2*j)/M)


# ---- planted functions ---------------------------------------------------------------------------------------------
def planted_coef(case, n):
    """Taylor coefficients about 0 of f = u/2 + 11/16 u^2 - u^3/4 + u^4 (3 core + 2/(1 - u/0.9))."""
    g = [mp.mpf(0)]*(n + 1)
    if case == 'sqrt':
        s = mp.mpf('-0.056')
        for i in range(n + 1):
            g[i] = 3*mp.binomial(2*i, i)/mp.mpf(4)**i*(1/s)**i
    else:
        s = mp.mpf('0.095')*mp.expjpi(mp.mpf('2.05')/mp.pi)
        b, cc = -2*mp.re(1/s), 1/abs(s)**2
        f = [mp.mpf(1), -b/2]
        for i in range(1, n):
            f.append(-((i + mp.mpf(1)/2)*b*f[i] + i*cc*f[i - 1])/(i + 1))
        for i in range(n + 1):
            g[i] = 3*f[i]
    for i in range(n + 1):
        g[i] += 2/mp.mpf('0.9')**i
    a = [mp.mpf(0)]*(n + 1)
    a[1], a[2], a[3] = mp.mpf(1)/2, mp.mpf(11)/16, -mp.mpf(1)/4
    for i in range(n - 3):
        a[i + 4] += g[i]
    return a


def planted_eval(case, adj7, u):
    """Closed form of the planted function (its Maclaurin series does not reach the nodes): the same f as
    planted_coef plus adj7 u^7 (the dyadic adjustment of a_7)."""
    if case == 'sqrt':
        core = (1 - u/mp.mpf('-0.056'))**(-mp.mpf(1)/2)
    else:
        s = mp.mpf('0.095')*mp.expjpi(mp.mpf('2.05')/mp.pi)
        core = ((1 - u/s)*(1 - u/mp.conj(s)))**(-mp.mpf(1)/2)
    g = 3*core + 2/(1 - u/mp.mpf('0.9'))
    return u/2 + mp.mpf(11)/16*u**2 - u**3/4 + u**4*g + adj7*u**7


# ---- the estimator -------------------------------------------------------------------------------------------------
def analyze(c, r, M, vals, rel, sigma, kmax, Kcap, geom=1):
    fs = [vals[j] for j in range(M//2 + 1)]
    Kf = min(Kcap, M - 1)
    b = sing.cauchy([(r, M, fs)], Kf)[0]
    fs2 = [fs[j] for j in range(0, M//2 + 1, 2)]
    b2 = sing.cauchy([(r, M//2, fs2)], Kf)[0]
    s2 = sum((1 if j in (0, M//2) else 2)*max(5*rel[j], sigma)**2 for j in range(M//2 + 1))
    err = [r**(-m)*mp.sqrt(s2)/M for m in range(Kf + 1)]
    qs = [abs(b2[k] - b[k])/abs(b[k]) for k in range(1, min(Kf//2, M//2 - 8) + 1)]
    q = max(qs)
    cg = c*geom
    res = []
    for k in range(kmax + 1):
        # partial sums over K
        S, term, noise, alias = {}, {}, {}, {}
        s = mp.mpf(0); ns = mp.mpf(0); al = mp.mpf(0)
        for m in range(k, Kf + 1):
            cm = mp.binomial(m, k)*cg**(m - k)
            t = cm*b[m]*(-1)**(m - k)
            s += t; ns += err[m]*cm; al += q**2*abs(b[m])*cm
            S[m], term[m], noise[m], alias[m] = s, abs(t), ns, al
        best = None
        for K in range(k + 10, Kf + 1):
            if err[K] > mp.mpf('0.1')*abs(b[K]):
                continue
            trunc = max(term[K], abs(S[K] - S[K - 5]))
            e = noise[K] + alias[K] + trunc
            if best is None or e < best[0]:
                best = (e, K, noise[K], alias[K], trunc)
        res.append(dict(k=k, a=S[best[1]], e=best[0], K=best[1], noise=best[2], alias=best[3], trunc=best[4]))
    return res, b, err, q


def verdict(a, e, k):
    sc = mp.mpf(2)**(2*k + 3)
    n = mp.nint(a*sc)
    off = abs(a*sc - n)
    es = e*sc
    chance = min(mp.mpf(1), 4*es)
    if es > mp.mpf('0.05'):
        v = 'no test'
    elif off <= 2*es:
        v = 'support'
    elif off > 3*es:
        v = 'REFUTED'
    else:
        v = 'undecided'
    return int(n), off/es, es, chance, v


def main(argv):
    opts = dict(a.split('=', 1) for a in argv if a.startswith('--'))
    args = [a for a in argv if not a.startswith('--')]
    cs, rs, M, nodes, out = args[0], args[1], int(args[2]), args[3], args[4]
    c, r = mp.mpf(cs), mp.mpf(rs)
    kmax = int(opts.get('--kmax', 10))
    sigma = mp.mpf(opts.get('--sigma', '1e-45'))
    Kcap = int(opts.get('--Kcap', 110))
    mut = opts.get('--mutate')
    planted = opts.get('--planted')
    shift = mp.mpf(opts.get('--shift', 5 if mut == 'shift' else 0))
    vals, rel = load_nodes(nodes, cs, rs, M)
    miss = [j for j in range(M//2 + 1) if j not in vals]
    if miss:
        print('missing nodes j =', miss); return 2
    bad_nodes = [j for j in vals if rel[j] > mp.mpf('1e-30')]
    print('circle c=%s r=%s M=%d: %d nodes, max planted_rel %s (criterion 1e-30: %s)' % (
        cs, rs, M, len(vals), mp.nstr(max(rel.values()), 3), 'ok' if not bad_nodes else 'FAIL j=%s' % bad_nodes))
    geom = mp.mpf('1.01') if mut == 'geom' else 1
    truth = None
    if planted:
        coefs = planted_coef(planted, Kcap + 5)
        a7 = coefs[7]
        adj7 = mp.nint(a7*2**17)/mp.mpf(2)**17 - a7       # makes a_7 the dyadic number with 2^17 a_7 an integer
        coefs[7] += adj7
        rng = random.Random(int(opts.get('--seed', 1)))
        def make(adj7):
            nv = {}
            for j in range(M//2 + 1):
                u = node_u(c, r, M, j)
                s = max(5*rel[j], sigma)
                nz = mp.mpc(rng.gauss(0, 1), rng.gauss(0, 1))/mp.sqrt(2)*s
                if j in (0, M//2):
                    nz = mp.mpf(nz.real)
                nv[j] = planted_eval(planted, adj7, u) + nz
            return nv
        if shift != 0:
            r0, _, _, _ = analyze(c, r, M, make(adj7), rel, sigma, kmax, Kcap)
            rng = random.Random(int(opts.get('--seed', 1)))
            coefs[7] += shift*r0[7]['e']; adj7 += shift*r0[7]['e']
            print('planted a_7 shifted by %s stated errors (%s)' % (mp.nstr(shift, 3), mp.nstr(shift*r0[7]['e'], 3)))
        vals = make(adj7)
        truth = coefs
        if mut == 'node':
            base = analyze(c, r, M, vals, rel, sigma, kmax, Kcap)[0]
            vals[5] = vals[5]*(1 + mp.mpf('1e-18'))
    res, b, err, q = analyze(c, r, M, vals, rel, sigma, kmax, Kcap, geom)
    old = opts.get('--subset_compare')
    if old and not planted:
        # N11: the M/2 nodes with even j reproduce series_center.py's b_k on the same circle (160-bit nodes)
        ob = [mp.mpf(r_[1]) for r_ in list(csv.reader(open(old)))[1:]]
        sub = sing.cauchy([(r, M//2, [vals[j] for j in range(0, M//2 + 1, 2)])], 20)[0]
        worst = max(abs(sub[k] - ob[k])/abs(ob[k]) for k in range(21))
        print('N11  b_k (k <= 20) from the even-j nodes against %s: largest relative difference %s (bound 1e-8): %s' % (
            os.path.basename(old), mp.nstr(worst, 3), 'ok' if worst <= mp.mpf('1e-8') else 'FAIL'))
        if worst > mp.mpf('1e-8'):
            return 1
    print('aliasing ratio q = %s; b_m usable (err <= 0.1 |b|) to m = %d' % (mp.nstr(q, 3), max(i for i in range(len(err)) if err[i] <= mp.mpf('0.1')*abs(b[i]))))
    print('%2s %-30s %9s %4s %9s %9s %9s | %12s %8s %9s %8s %s' % ('k', 'a_k', 'e_k', 'K*', 'noise', 'alias', 'trunc', '2^(2k+3) a_k', 'off/err', '2^(2k+3)e', 'chance', 'verdict'))
    ok = True
    hb = hc = None
    if opts.get('--routeB'):
        # route B: the perturbation hierarchy (large_d_hierarchy.py --out=), its stated error the difference of two runs
        hb = {int(r_['k']): mp.mpf(r_['a_k']) for r_ in csv.DictReader(open(opts['--routeB']))}
        hc = {int(r_['k']): mp.mpf(r_['a_k']) for r_ in csv.DictReader(open(opts['--routeB_err']))} if opts.get('--routeB_err') else None
    with open(out, 'w') as fh:
        fh.write('k,a_k,stated_error,a_k_routeB,stated_error_B,K_star,noise,alias,trunc\n')
        for d in res:
            k = d['k']
            bv, be = (d['a'], d['e']) if hb is None or k not in hb else (hb[k], (abs(hb[k] - hc[k]) if hc else mp.mpf('1e-35')))
            fh.write('%d,%s,%s,%s,%s,%d,%s,%s,%s\n' % (k, mp.nstr(d['a'], 30), mp.nstr(d['e'], 3), mp.nstr(bv, 30), mp.nstr(be, 3), d['K'], mp.nstr(d['noise'], 3), mp.nstr(d['alias'], 3), mp.nstr(d['trunc'], 3)))
            if k >= 1:
                n, z, es, ch, v = verdict(d['a'], d['e'], k)
                print('%2d %-30s %9s %4d %9s %9s %9s | %12d %8.2f %9s %8s %s' % (k, mp.nstr(d['a'], 22), mp.nstr(d['e'], 3), d['K'], mp.nstr(d['noise'], 2), mp.nstr(d['alias'], 2), mp.nstr(d['trunc'], 2), n, float(z), mp.nstr(es, 3), mp.nstr(ch, 2), v))
    if hb is not None and truth is None:
        print('N12  shooting a_k against the hierarchy (route B), k = 1..%d:' % min(10, kmax))
        bad12 = 0
        for d in res[1:min(10, kmax) + 1]:
            t = abs(d['a'] - hb[d['k']])/d['e']
            bad12 += t > 3
            print('  k=%-2d shooting - hierarchy = %s, in stated errors %s %s' % (d['k'], mp.nstr(d['a'] - hb[d['k']], 3), mp.nstr(t, 3), 'ok' if t <= 3 else 'FAIL'))
        print('N12 (all within 3 stated errors): %s' % ('ok' if not bad12 else 'FAIL'))
        return 1 if bad12 else 0
    if truth is not None:
        print('planted truth: |a_k(est) - a_k(true)| / e_k, k = 1..%d' % min(9, kmax))
        worst = 0
        for d in res[1:min(9, kmax) + 1]:
            t = abs(d['a'] - truth[d['k']])/d['e']
            worst = max(worst, t)
            print('  k=%d  %s  (true %s)' % (d['k'], mp.nstr(t, 3), mp.nstr(truth[d['k']], 15)))
        n7, z7, es7, ch7, v7 = verdict(res[7]['a'], res[7]['e'], 7)
        passed = worst <= 2
        if shift != 0:
            # the planted a_7 is moved off the lattice by `shift` stated errors: N2 must classify it REFUTED (when 2^17 e_7 <= 0.05)
            fires = (v7 == 'REFUTED') if es7 <= mp.mpf('0.05') else None
            print('shifted planted a_7 (%s stated errors): verdict %s (offset %s stated errors): %s' % (
                mp.nstr(shift, 3), v7, mp.nstr(z7, 3), 'control fires' if fires else ('no test at this error' if fires is None else 'control DOES NOT fire')))
            return 0 if fires else 1
        if es7 <= mp.mpf('0.05'):
            passed &= (v7 == 'support')       # the dyadic planted a_7 must pass
        print('planted check (all k <= 9 within 2 stated errors, a_7 classified %s): %s' % (v7, 'pass' if passed else 'FAIL'))
        if mut == 'node':
            # a damaged node must show: the planted check fails or the stated error of a_7 grows by more than 3x
            grown = res[7]['e'] > 3*base[7]['e']
            print('mutated (node): stated e_7 %s -> %s; %s' % (mp.nstr(base[7]['e'], 3), mp.nstr(res[7]['e'], 3), 'control fires' if (not passed or grown) else 'control DOES NOT fire'))
            return 0 if (not passed or grown) else 1
        if mut:
            print('mutated (%s): %s' % (mut, 'check FAILS (control fires)' if not passed else 'check passed (control DOES NOT fire)'))
            return 0 if not passed else 1
        return 0 if passed else 1
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
