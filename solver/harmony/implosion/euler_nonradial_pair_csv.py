# pair_res*.csv and pair_n5_*_res*.csv of euler_nonradial_pair.py in DIR -> DIR/pair_l.csv
# usage: euler_nonradial_pair_csv.py DIR
import csv, os, sys
from mpmath import mp, mpf, mpc, nstr
mp.dps = 30
O = os.path.join(sys.argv[1], '')
def rd(p):
    return {int(r['l']): r for r in csv.DictReader(open(O + p))} if os.path.exists(O + p) else {}
sets = [('r3', 'pair', 'pair_res1.csv', 'pair_res2.csv'), ('r5', 'pair A (Im 0.48 at l = 4)', 'pair_n5_A_res1.csv', 'pair_n5_A_res2.csv'), ('r5', 'pair B (Im 0.13 at l = 5)', 'pair_n5_B_res1.csv', 'pair_n5_B_res2.csv')]
with open(O + 'pair_l.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['profile', 'branch', 'l', 're_lambda', 'im_lambda', 'step_re', 'step_im', 'rel_diff_res1_res2', 'zero_test_res1', 'zero_test_res2', 'accepted_A1', 'note'])
    for prof, br, p1, p2 in sets:
        a = rd(p1); b = rd(p2); prev = None
        for l in sorted(a):
            za = mpc(mpf(a[l]['re']), mpf(a[l]['im']))
            d = ''; zt2 = ''; acc = ''
            if l in b:
                zb = mpc(mpf(b[l]['re']), mpf(b[l]['im'])); d = abs(za - zb) / abs(za); zt2 = b[l]['zero_test']
                acc = bool(d < mpf('1e-12') and mpf(a[l]['zero_test']) < mpf('1e-12'))
            st = (za - prev) if prev is not None else None
            note = ''
            if d != '' and not acc: note = 'resolutions differ by more than 1e-12 (series truncation at K 60/80 grows with l)'
            if d == '': note = 'no resolution-2 value'
            w.writerow([prof, br, l, a[l]['re'], a[l]['im'], nstr(st.real, 8) if st is not None else '', nstr(st.imag, 8) if st is not None else '',
                        nstr(d, 3) if d != '' else '', a[l]['zero_test'], zt2, acc, note])
            prev = za
print('done')
