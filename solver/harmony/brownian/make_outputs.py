"""Merge the analysis outputs into series.csv and singularity.csv (Brownian alpha_max(u) step 3).
Usage: make_outputs.py series_a.csv series_b.csv sing_a.csv sing_b.csv out_series.csv out_sing.csv
series.csv: k, a_k from the first series (route A: Cauchy about c_A, re-expanded to u = 0), its stated error, a_k from
route B, its stated error, |A - B|, and `reliable` = 1 when the stated error of A is below 1e-2 |a_k|; route B (center 0.10, a longer re-expansion) is
truncation-limited and its stated error is 4-6 times too small (diff_over_stated_B column).
singularity.csv: the DA clusters of both centers as analyzed (relaxed cluster settings), one row each, plus the
median over the complex-pair rows (|Im u_s| > 0.01) and the per-key spread. `validated` is 'no' for all rows: the planted
test at the default settings returns no cluster on these coefficients, and the relaxed settings fail the planted test.
"""
import sys, csv
import mpmath as mp

mp.mp.dps = 50
A = list(csv.reader(open(sys.argv[1])))[1:]
B = list(csv.reader(open(sys.argv[2])))[1:]
with open(sys.argv[5], 'w') as fh:
    fh.write('k,a_k,stated_error,a_k_routeB,stated_error_B,abs_diff,diff_over_stated_B,reliable\n')
    for k in range(min(len(A), len(B))):
        a, ea, b, eb = mp.mpf(A[k][1]), mp.mpf(A[k][2]), mp.mpf(B[k][1]), mp.mpf(B[k][2])
        d = abs(a - b)
        rel = 1 if (k == 0 or ea < mp.mpf('1e-2')*abs(a)) else 0
        fh.write('%d,%s,%s,%s,%s,%s,%s,%d\n' % (k, mp.nstr(a, 30), mp.nstr(ea, 3), mp.nstr(b, 30), mp.nstr(eb, 3), mp.nstr(d, 3), mp.nstr(d/eb, 3), rel))
rows = []
for fn in sys.argv[3:5]:
    rows += [r for r in list(csv.reader(open(fn)))[1:]]
pairs = [r for r in rows if abs(float(r[3])) > 0.01]
with open(sys.argv[6], 'w') as fh:
    fh.write('source,center,K,u_re,u_im,radius,arg_rad,D_re,D_im,exponent,spread_exponent,spread_u,support,napprox,validated\n')
    for r in rows:
        fh.write('DA,%s\n' % ','.join(r + ['no']))
    if pairs:
        import statistics as st
        col = lambda i, f=float: [f(r[i]) for r in pairs]
        ur = st.median(col(2)); ui = st.median([abs(x) for x in col(3)]); rad = st.median(col(4))
        arg = st.median([abs(x) for x in col(5)])
        D = 1/complex(ur, ui)
        ex = col(8)
        fh.write('median of %d complex-pair rows (Im sign dropped),-,-,%.6f,%.6f,%.6f,%.4f,%.4f,%.4f,%.3f,-,-,-,-,no\n' % (
            len(pairs), ur, ui, rad, arg, D.real, abs(D.imag), st.median(ex)))
        fh.write('range over the complex-pair rows,-,-,%.5f..%.5f,%.5f..%.5f,%.5f..%.5f,%.4f..%.4f,-,-,%.3f..%.3f,-,-,-,-,no\n' % (
            min(col(2)), max(col(2)), min(abs(x) for x in col(3)), max(abs(x) for x in col(3)), min(col(4)), max(col(4)),
            min(abs(x) for x in col(5)), max(abs(x) for x in col(5)), min(ex), max(ex)))
