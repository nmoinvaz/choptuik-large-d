"""Tables and the 'what the path meets' analysis for the polished L-paths of lpath.py follow.
  lpath_tables.py RAWDIR [--out OUTDIR]
Reads RAWDIR/path_A_N151.jsonl, path_A_N201.jsonl, path_B_N151.jsonl, path_B_N201.jsonl.  Writes lpath_A.csv, lpath_B.csv and
tables.md in OUTDIR, prints the checks P1 (path A), P2 (path B), P3 (both tables), P7 (the limit at L = 0) and P8 (what the paths
meet).  Exit 1 if a pass rule fails.
"""
import os, sys, json, argparse, csv
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '..', '..', 'proof'))
import lpath as lp
import la


def load(fn):
    rows = {}
    for line in open(fn):
        d = json.loads(line)
        rows[round(d['L'], 9)] = d
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('rawdir'); ap.add_argument('--out', default='')
    a = ap.parse_args()
    out = a.out or a.rawdir
    mp.mp.dps = 40
    q, v0 = lp.consts(3)
    P = lp.C.profile(3)
    qm = mp.mpf(str(P.q)); v0m = (qm - 1) / (3 * mp.mpf(1) / 5)
    thr = q - 1 - v0                                  # the L-independent threshold, k_v = 0
    ok = True
    md = []
    summary = {}
    for p, name in (('A', 'path A: the l = 1 zero of r(3), L = 2 down to 0'), ('B', 'path B: the radial 0.72717, L = 0 up to 2')):
        r1 = load(os.path.join(a.rawdir, f'path_{p}_N151.jsonl')); r2 = load(os.path.join(a.rawdir, f'path_{p}_N201.jsonl'))
        Ls = sorted(set(r1) & set(r2), reverse=(p == 'A'))
        miss = (set(r1) ^ set(r2))
        print(f'{name}: {len(r1)} points at N\' = 151, {len(r2)} at N\' = 201, {len(Ls)} common' + (f'; unmatched L: {sorted(miss)}' if miss else ''))
        rows = []
        for L in Ls:
            d1, d2 = r1[L], r2[L]
            l1, l2 = mp.mpf(d1['lam']), mp.mpf(d2['lam'])
            ell = (-1 + mp.sqrt(1 + 4 * mp.mpf(str(L)))) / 2
            ks = ell - 1
            kv = -(l2 - qm + 1 + v0m) / (qm + v0m)
            lth = qm - 1 - v0m - (qm + v0m) * (ell - 1)
            rows.append(dict(L=L, ell=float(ell), lam201=l2, lam151=l1, diff=abs(l1 - l2), step=max(d1['newton_step'], d2['newton_step']),
                             resid=max(d1['resid'], d2['resid']), ks=ks, kv=kv, dk=kv - ks, lth=lth, above=l2 - lth,
                             gapc=d2['gap_conv'], convd=d2['conv_d'], ov=d2['overlap']))
        with open(os.path.join(out, f'lpath_{p}.csv'), 'w', newline='') as fh:
            wr = csv.writer(fh)
            wr.writerow(['L', 'ell', 'lam_N201', 'lam_N151', 'abs_diff_resolutions', 'last_newton_step', 'k_s', 'k_v', 'k_v_minus_k_s',
                         'lam_threshold_kv_eq_ks', 'lam_minus_threshold', 'gap_to_other_converged', 'overlap'])
            for r in rows:
                wr.writerow([r['L'], '%.12f' % r['ell'], mp.nstr(r['lam201'], 28), mp.nstr(r['lam151'], 28), mp.nstr(r['diff'], 4),
                             '%.1e' % r['step'], mp.nstr(r['ks'], 10), mp.nstr(r['kv'], 10), mp.nstr(r['dk'], 6), mp.nstr(r['lth'], 14),
                             mp.nstr(r['above'], 6), '%.4g' % r['gapc'], '%.5f' % r['ov']])
        dmax = max(r['diff'] for r in rows); smax = max(r['step'] for r in rows)
        # P1/P2 pass rules
        okp = dmax < 1e-9 and smax < 1e-30 and len(r1) == len(r2) == 126
        ok &= okp
        print(f'  P{"1" if p == "A" else "2"}: max |lam(N\'=151) - lam(N\'=201)| = {mp.nstr(dmax, 3)} at L = '
              f'{max(rows, key=lambda r: r["diff"])["L"]}; max last Newton step {smax:.1e}; max residual {max(r["resid"] for r in rows):.1e}; '
              f'min overlap {min(r["ov"] for r in rows):.5f}; min gap to another converged eigenvalue {min(r["gapc"] for r in rows):.3f} at L = '
              f'{min(rows, key=lambda r: r["gapc"])["L"]}; max conv. distance {max(r["convd"] for r in rows):.1e}  -> {"PASS" if okp else "FAIL"}')
        first, last = rows[0], rows[-1]
        print(f'  start L = {first["L"]}: {mp.nstr(first["lam201"], 20)};  end L = {last["L"]}: {mp.nstr(last["lam201"], 25)} (N\' = 201), '
              f'{mp.nstr(last["lam151"], 25)} (N\' = 151)')
        summary[p] = rows
        # sign changes
        for key, label in (('dk', 'k_v - k_s'), ('above', 'lam - lam_threshold(L)')):
            ch = [(rows[i]['L'], rows[i + 1]['L']) for i in range(len(rows) - 1) if (rows[i][key] > 0) != (rows[i + 1][key] > 0)]
            print(f'  sign changes of {label}: {ch}')
        ch = [(rows[i]['L'], rows[i + 1]['L']) for i in range(len(rows) - 1) if (rows[i]['lam201'] > thr) != (rows[i + 1]['lam201'] > thr)]
        print(f'  crossings of lam = q - 1 - v0 = {thr:.8f} (k_v = 0): {ch}')
        for j in (1, 2):
            print(f'  min over the path of |k_v - k_s - {2 * j}| = {mp.nstr(min(abs(r["dk"] - 2 * j) for r in rows), 5)}')
        print(f'  range of k_v - k_s: {mp.nstr(min(r["dk"] for r in rows), 5)} .. {mp.nstr(max(r["dk"] for r in rows), 5)}; '
              f'range of lam: {mp.nstr(min(r["lam201"] for r in rows), 8)} .. {mp.nstr(max(r["lam201"] for r in rows), 8)}')
    # ---- P3 / P7: end values and the extrapolation of path A in l
    A = summary['A']; B = summary['B']
    a0 = [r for r in A if r['L'] == 0.0][0]; b2 = [r for r in B if r['L'] == 2.0][0]
    b0 = [r for r in B if r['L'] == 0.0][0]; a2 = [r for r in A if r['L'] == 2.0][0]
    c0 = 2 * qm - 1
    print(f'\nP3 end values (N\' = 201, 25 digits): path A at L = 0: {mp.nstr(a0["lam201"], 25)}   2q - 1 = {mp.nstr(c0, 25)}   '
          f'difference {mp.nstr(abs(a0["lam201"] - c0), 3)}')
    print(f'   path A at L = 2: {mp.nstr(a2["lam201"], 25)}  (the l = 1 zero 0.7188230980035892)')
    print(f'   path B at L = 0: {mp.nstr(b0["lam201"], 25)}  (radial 0.7271690447665715)')
    print(f'   path B at L = 2: {mp.nstr(b2["lam201"], 25)}   q - 1 = {mp.nstr(qm - 1, 25)}   difference {mp.nstr(abs(b2["lam201"] - (qm - 1)), 3)}')
    ok &= bool(abs(a0['lam201'] - c0) < 1e-9)
    # extrapolation of path A in l to l = 0 (float64 la.polyfit): lam(l) with l = ell(L), points L = 0.01 .. 0.12
    pts = [r for r in A if 0.0 < r['L'] <= 0.12]
    x = np.array([r['ell'] for r in pts]); y = np.array([float(r['lam201']) for r in pts])
    print(f'\nP7 extrapolation of path A to l = 0 from {len(pts)} points with L in (0, 0.12], polynomial in l (la.polyfit, float64):')
    vals = []
    for deg in range(3, 8):
        co = la.polyfit(x, y, deg)
        vals.append((deg, float(co[-1])))
        print(f'   degree {deg}: lam(l = 0) = {co[-1]:.12f}, slope dlam/dl = {co[-2]:.6f}')
    spread = max(v for d, v in vals) - min(v for d, v in vals)
    print(f'   2q - 1 = {float(c0):.12f}; spread over degrees 3..7 (a spread over fit choices, not an enclosure) = {spread:.1e}; '
          f'|degree-7 value - (2q - 1)| = {abs(vals[-1][1] - float(c0)):.1e};  slope of the threshold curve d lam_th/dl = -(q+v0) = {-(q + v0):.6f}')
    p7_main = bool(abs(vals[-1][1] - float(c0)) < 1e-9)
    print(f'   P7 rule as written (< 1e-9) on the main grid: {"PASS" if p7_main else "FAIL"} (a polynomial in l over l up to 0.11 is limited by the radius of the series; the nearest candidate '
          f'for that limit is the crossing with a spurious eigenvalue at L = 0.3125, l = 0.25: not tested)')
    fn = os.path.join(a.rawdir, 'path_Asmall_N201.jsonl')
    if os.path.exists(fn):
        sm = [json.loads(x) for x in open(fn)]
        sm = [d for d in sm if 0 < d['L'] <= 0.01]
        xs = np.array([d['ell'] for d in sm]); ys = np.array([float(mp.mpf(d['lam'])) for d in sm])
        print(f'   refined grid: {len(sm)} points with L from {min(d["L"] for d in sm)} to {max(d["L"] for d in sm)} (N\' = 201):')
        vv = []
        for deg in range(2, 6):
            co = la.polyfit(xs, ys, deg)
            vv.append(float(co[-1]))
            print(f'   degree {deg}: lam(l = 0) = {co[-1]:.14f}, slope {co[-2]:.8f}')
        sp = max(vv) - min(vv)
        print(f'   spread over degrees 2..5 (a spread over fit choices) = {sp:.1e}; |degree-5 value - (2q - 1)| = {abs(vv[-1] - float(c0)):.1e}')
        ok &= bool(abs(vv[-1] - float(c0)) < 1e-9)
    else:
        ok &= p7_main
    print('\nTABLES PASS' if ok else '\nTABLES FAILED')
    # markdown tables
    with open(os.path.join(out, 'tables.md'), 'w') as fh:
        for p, nm in (('A', 'Path A (l = 1 zero, L from 2 down to 0)'), ('B', 'Path B (radial 0.72717, L from 0 up to 2)')):
            fh.write(f'### {nm}\n\n| L | l(L) | lambda (N\' = 201) | \\|N\' 151 - 201\\| | k_s | k_v | k_v - k_s | lambda - lambda_th(L) | gap |\n|---|---|---|---|---|---|---|---|---|\n')
            rws = summary[p]
            keep = [r for r in rws if (abs(r['L'] * 10 - round(r['L'] * 10)) < 1e-9) or r['L'] in (0.01, 0.02, 0.03, 0.05, 0.07)]
            for r in keep:
                fh.write(f"| {r['L']:.2f} | {r['ell']:.4f} | {mp.nstr(r['lam201'], 16)} | {mp.nstr(r['diff'], 2)} | {mp.nstr(r['ks'], 5)} | "
                         f"{mp.nstr(r['kv'], 5)} | {mp.nstr(r['dk'], 4)} | {mp.nstr(r['above'], 4)} | {r['gapc']:.3f} |\n")
            fh.write('\n')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
