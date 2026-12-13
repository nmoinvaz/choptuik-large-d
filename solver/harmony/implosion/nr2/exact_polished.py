"""A4 on the polished (arb) values: |lam - q| and |lam - (q-1)| of the l = 1 translation and boost eigenvalues at the two
D1 resolutions N' = 151 and 201 (and the other runs, for the record). Exit 0 iff both modes are < 1e-9 at both."""
import sys, os, json
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import colloc as C
RAW_ROOT = os.environ.get('NR2_RAW', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', '..', 'choptuik-large-d-raw', 'AC75d-sprite3'))  # raw folder of the runs
mp.mp.dps = 40
ok = True
for n in (3, 5):
    q = C.profile(n).q
    rows = [json.loads(l) for l in open(os.path.join(RAW_ROOT, f'polish/polish_n{n}.jsonl'))]
    print(f'n = {n}: q = {mp.nstr(q, 15)}')
    for key in ((101, 15), (151, 23), (201, 31), (151, 30), (201, 41)):
        e = {}
        for r in rows:
            if r['ell'] != 1 or r.get('lost') or (r['Np'], r['js']) != key:
                continue
            z = mp.mpc(mp.mpf(r['re']), mp.mpf(r['im']))
            for nm, ex in (('q', q), ('q-1', q - 1)):
                if abs(z - ex) < 1e-2:
                    e[nm] = abs(z - ex)
        print(f"   N' {key[0]:>3} js {key[1]:>2}:  |lam - q| = {mp.nstr(e['q'], 3):>9}   |lam - (q-1)| = {mp.nstr(e['q-1'], 3):>9}")
        if key in ((151, 23), (201, 31)):
            ok &= e['q'] < 1e-9 and e['q-1'] < 1e-9
print('POLISHED EXACT MODES < 1e-9 at D1 N\' = 151 and 201' if ok else 'POLISHED EXACT MODES NOT WITHIN 1e-9')
sys.exit(0 if ok else 1)
