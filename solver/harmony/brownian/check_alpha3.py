"""alpha_max(3) from sweep_D.py runs at two precisions against the pilot's 30 digits (notes/HARMONY.md).

  python3 check_alpha3.py sweep130.jsonl sweep210.jsonl [--mutate=digit]

Each file holds a line with D = "3" (sweep_D.py 130 3 <file>, sweep_D.py 210 3 <file>). Passes when
 (1) both values round to the pilot's 30 digits,
 (2) the two values agree to 1e-30 (the 130-bit error is about 3e-36).
--mutate=digit changes the last pilot digit, and the check must then fail. Exit status 1 on a failure.
"""
import sys, json
import mpmath as mp

mp.mp.dps = 60
REF = '2.20973303559222629520713658705'


def value(path):
    recs = [json.loads(l) for l in open(path)]
    recs = [r for r in recs if r['D'] == '3']
    assert recs, 'no D = 3 line in %s' % path
    return recs[-1]['prec'], mp.mpf(recs[-1]['alpha_max'])


if __name__ == '__main__':
    files = [a for a in sys.argv[1:] if not a.startswith('--')]
    ref = REF[:-1] + '6' if '--mutate=digit' in sys.argv else REF
    ok = True
    vals = []
    for p in files:
        prec, v = value(p)
        vals.append(v)
        got = mp.nstr(v, 30)
        good = got == ref
        ok &= good
        print('%3d bits: alpha_max(3) = %s  -> 30 digits %s  pilot %s  %s' % (prec, mp.nstr(v, 45), got, ref, 'ok' if good else 'FAIL'))
    d = abs(vals[0] - vals[1])
    good = d < mp.mpf('1e-30')
    ok &= good
    print('|%d-bit - %d-bit| = %s %s' % (value(files[0])[0], value(files[1])[0], mp.nstr(d, 3), 'ok' if good else 'FAIL'))
    print('check', 'passes' if ok else 'FAILS')
    sys.exit(0 if ok else 1)
