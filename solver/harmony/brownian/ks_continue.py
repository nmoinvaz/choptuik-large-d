"""Pilot continuation in D of the two non-explicit alpha = 2 profiles, D = 3 -> DMAX by steps H, each step at
110 bits (X 13) and 150 bits (X 14), as ks_profile2.py. Predictor: zeroth order at the first step, then linear
extrapolation of (ln z, A) in D. Output: one json line per step with both precisions' z and their relative difference
(that difference is the agreement of two precisions, not an enclosure).
   python3 ks_continue.py PROFILE(2|3) DMAX H OUT.jsonl
   python3 ks_continue.py csv RUNDIR OUT.csv    the jsonl files of RUNDIR as one table, with the D = 3 starts of
                                                notes/HARMONY.md (the raw-data folder AC23-sprite1/cont made data/ks_continuation.csv)"""
import sys, json, time, csv, glob, os

START = {'2': '1814.357885871210126270700', '3': '167280.6751533805806219463'}   # z at D = 3, ks_profile2.py


def to_csv(rundir, out):
    rows = {}
    for f in sorted(glob.glob(os.path.join(rundir, 'profile*.jsonl'))):
        for line in open(f):
            r = json.loads(line)
            k = (r['profile'], r['D'])
            if k in rows and rows[k]['z150'] != r['z150']:
                sys.exit('runs disagree at %s: %s and %s' % (k, rows[k]['z150'], r['z150']))
            rows[k] = r
    with open(out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['profile', 'D', 'z', 'A', 'rel_diff_110_150'])
        for p in sorted(START):
            w.writerow([p, '3', START[p], '', ''])
            for k in sorted((k for k in rows if k[0] == p), key=lambda k: float(k[1])):
                r = rows[k]
                w.writerow([p, r['D'], r['z150'], r['A150'], r['rel_diff_110_150']])
    print('wrote', out, len(rows) + len(START), 'rows')


if sys.argv[1] == 'csv':
    to_csv(sys.argv[2], sys.argv[3])
    sys.exit(0)
prof, DMAX, H, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
import flint
from flint import arb
import sp_bvp2 as B
z0, A0 = {'2': ('2300', '1.6'), '3': ('150000', '1.3')}[prof]
cfg = ((110, '13'), (150, '14'))
hist = []   # (D, ln z, A) from the 150-bit solves
D = 3.0
state = {}
for prec, X in cfg:
    flint.ctx.prec = prec
    tol = arb(2)**(-prec + 20)
    P = B.Prob('3', X, '2', 26)
    z, A = B.z_of_alpha(P, arb(2), arb(A0), arb(z0), tol)
    state[prec] = (z, A)
hist.append((3.0, state[150][0].log(), state[150][1]))
n = 0
while D < DMAX - 1e-9:
    D = round(D + H, 6)
    Ds = repr(D)
    t = time.time()
    if len(hist) >= 2:
        (Da, la, Aa), (Db, lb, Ab) = hist[-2], hist[-1]
        w = arb(D - Db)/arb(Db - Da)
        lz, Ag = lb + (lb - la)*w, Ab + (Ab - Aa)*w
    else:
        lz, Ag = hist[-1][1], hist[-1][2]
    zg = lz.exp()
    res = {}
    for prec, X in cfg:
        flint.ctx.prec = prec
        tol = arb(2)**(-prec + 20)
        P = B.Prob(Ds, X, '2', 26)
        z, A = B.z_of_alpha(P, arb(2), arb(str(Ag.mid().str(30, radius=False))), arb(str(zg.mid().str(30, radius=False))), tol)
        res[prec] = (z, A)
    flint.ctx.prec = 150
    rel = abs(res[110][0] - res[150][0])/res[150][0]
    hist.append((D, res[150][0].log(), res[150][1]))
    rec = dict(profile=prof, D=Ds, z110=res[110][0].str(25, radius=False), z150=res[150][0].str(25, radius=False),
               A150=res[150][1].str(15, radius=False), rel_diff_110_150=rel.str(3, radius=False),
               z_pred=zg.str(8, radius=False), secs=round(time.time() - t, 1))
    print(json.dumps(rec), flush=True)
    with open(out, 'a') as fh:
        fh.write(json.dumps(rec) + '\n')
