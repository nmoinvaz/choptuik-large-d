#!/usr/bin/env python3
"""The table of #1175 step 4: one row per quoted number of check_numbers.py, its float64 margin and verdict, from the audit runs (float64_audit.py).

    python3 float64_audit_table.py --items ITEMS.json
        every item (check, label, computed, quoted, unit) of every check of check_numbers.py, to ITEMS.json
    python3 float64_audit_table.py ITEMS.json INVENTORY.json RUNDIR PILOT.json NOT_RUN.json OUT.csv SCRIPTS.csv
        INVENTORY.json   the inventory of #1175 step 1 (check -> kind, producing scripts), raw-data I1175-win2/inventory
        RUNDIR           the runs of step 3: specs.txt and, per run NAME, NAME.json (float64_audit.py --json), NAME.exit, NAME.time, NAME.err
        PILOT.json       check_numbers.py run under float64_audit.py (the checks that compute in process, and each check's own arithmetic)
        NOT_RUN.json     script -> why it has no valid run
        OUT.csv          the table (data/float64_audit.csv); SCRIPTS.csv: one row per run

A row's error is the largest relative float64 error of any audited call on the check's path: the calls of the check's own code (the pilot, found
through the calling chain) and of its producing scripts (their runs, whole-script maxima). It is a bound at the level of the check, not of the number.
The margin and the verdict are float64_audit.margin and float64_audit.verdict, whose bar was written before the runs. Rows: audited (the margin and verdict
of the worst call; err_result against the result; err_fitted, err_first and err_last for a fit's fitted values and first and last components),
tolerance (scipy.optimize and scipy.integrate calls: the tolerance given against the quoted last digit), audited, no float64 call (the runs reached no
routine of the list), transcription (a published number copied by hand), arithmetic, not run (a producer that was not run, with the reason).
"""
import csv
import importlib.util
import json
import math
import os
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
spec = importlib.util.spec_from_file_location("float64_audit", os.path.join(HERE, "float64_audit.py"))
fa = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fa)          # margin(), verdict(), BAR_OK, BAR_WATCH


def export_items(out):
    """every item of every check of check_numbers.py"""
    sys.path.insert(0, ROOT)
    os.chdir(ROOT)
    s = importlib.util.spec_from_file_location("check_numbers", os.path.join(ROOT, "check_numbers.py"))
    cn = importlib.util.module_from_spec(s)
    sys.modules["check_numbers"] = cn
    s.loader.exec_module(cn)
    rows = []
    for fn in cn.CHECKS:
        for label, val, q, unit, txt in fn():
            rows.append(dict(check=fn.__name__, label=str(label), computed=float(val) if isinstance(val, (int, float)) and math.isfinite(float(val)) else None, quoted=float(q), unit=float(unit)))
    json.dump(rows, open(out, "w", encoding="utf-8"), indent=0)
    print(len(rows), "items of", len(cn.CHECKS), "checks")


if len(sys.argv) == 3 and sys.argv[1] == "--items":
    export_items(sys.argv[2])
    sys.exit(0)
if len(sys.argv) != 8:
    print(__doc__)
    sys.exit(2)
items_p, inv_p, rundir, pilot_p, notrun_p, out_p, scripts_p = sys.argv[1:8]
items = json.load(open(items_p, encoding='utf-8'))
inv = {r['check']: r for r in json.load(open(inv_p, encoding='utf-8'))}
pilot = json.load(open(pilot_p, encoding='utf-8'))
NOT_RUN = json.load(open(notrun_p, encoding='utf-8'))          # script -> reason, for producers with no valid run
TRANSCRIPTION = {'published_gamma', 'published_matter', 'rt_delta_d4', 'lowD_limits'}   # t5: marked transcription, no float64 row

specs = {}
for line in open(os.path.join(rundir, 'specs.txt'), encoding='utf-8'):
    if line.startswith('#') or not line.strip():
        continue
    n, cwd, to, script, args = (line.rstrip('\n').split('|') + [''])[:5]
    specs[n] = dict(cwd=cwd, script=script, args=args, timeout=int(to))


def read(n, ext):
    p = os.path.join(rundir, n + '.' + ext)
    return open(p, encoding='utf-8', errors='replace').read() if os.path.exists(p) else None


runs = {}
for n, sp in specs.items():
    ex = read(n, 'exit')
    if ex is None:
        continue
    j = None
    jp = os.path.join(rundir, n + '.json')
    if os.path.exists(jp):
        try:
            j = json.load(open(jp, encoding='utf-8'))
        except Exception:
            j = None
    err = read(n, 'err') or ''
    code = int(ex.strip())
    crashed = 'Traceback' in err or code in (124, 137, 9) or (code not in (0, 1) and 'usage' in err.lower())
    why = ''
    if code == 124:
        why = f"over {sp['timeout'] // 60} min: stopped at the timeout (cost at least {sp['timeout']} s)"
    elif crashed:
        last = [l for l in err.strip().splitlines() if l.strip()][-1:] or ['']
        why = 'stopped by an error: ' + last[0][:160]
    runs[n] = dict(name=n, script=sp['script'], exit=code, seconds=float(read(n, 'time') or 0), json=j, args=sp['args'], valid=(j is not None and not crashed), why=why)


EXTRA = ('err_fitted', 'err_first', 'err_last')
SITE = ('err_median', 'err_p90', 'err_last')            # the audited calls of the worst site: median, 90th percentile and last call (site_ prefix in the table)


def agg(sites, via_filter=None):
    """(err, err_result, cond, func, where, audited calls, extras) of the worst audited site; extras: the fit rows' fitted-value and component errors"""
    best, n = None, 0
    for s in sites:
        if s.get('tol') is not None:
            continue
        if via_filter is None:
            cands = [(s['max_err'], s['max_err_result'], s['max_cond'], s['audited'])]
        else:
            cands = [(v['max_err'], v['max_err_result'], v['max_cond'], v['audited']) for k, v in s.get('by_via', {}).items() if via_filter(k) and 'max_err' in v]
        for e, er, c, a in cands:
            n += a
            if best is None or e > best[0]:
                kept = [r for r in s.get('rows', []) if 'err' in r and (via_filter is None or via_filter(r.get('via', '')))]
                rx = max(kept, key=lambda r: r['err']) if kept else {}
                ex = {k: rx[k] for k in EXTRA if k in rx}
                ex.update({'site_' + k: s[k] for k in SITE if k in s})
                ex['site_calls'] = s['calls']
                best = (e, er, c, s['func'], s['where'], ex)
    return (best[:5] + (n, best[5])) if best else (None, None, None, None, None, n, {})


def tolrows(sites, via_filter=None):
    out = []
    for s in sites:
        if s.get('tol') is None:
            continue
        if via_filter is None:
            r = s['tol']
            out.append((r.get('tol_rel'), r.get('tol_abs'), s['func'], s['where'], r.get('explicit')))
        else:
            for k, v in s.get('by_via', {}).items():
                if via_filter(k) and 'tol_rel' in v:
                    out.append((v['tol_rel'], v['tol_abs'], s['func'], s['where'], v.get('explicit')))
    return out


per_check = {}
for c, r in inv.items():
    own = agg(pilot['sites'], via_filter=lambda k, c=c: c in k.split('>'))
    own_tol = tolrows(pilot['sites'], via_filter=lambda k, c=c: c in k.split('>'))
    ev = []
    if own[0] is not None or own_tol:
        ev.append(dict(source='check_numbers.py in process', err=own[0], err_result=own[1], cond=own[2], func=own[3], where=own[4], calls=own[5], extras=own[6], tol=own_tol, runs=['pilot_check_numbers']))
    needed = [p for p in r['producers'].split(';') if p] if r['kind'] == 'S' else []
    missing = []
    ran_names = []
    for p in needed:
        good = [x for x in runs.values() if x['script'] == p and x['valid']]
        if not good:
            bad = [x for x in runs.values() if x['script'] == p]
            missing.append((p, '; '.join(sorted({x['why'] for x in bad if x['why']})) or NOT_RUN.get(p, 'no run')))
            continue
        for x in good:
            a = agg(x['json']['sites'])
            ev.append(dict(source=f"producer {p} ({x['name']})", err=a[0], err_result=a[1], cond=a[2], func=a[3], where=a[4], calls=a[5], extras=a[6], tol=tolrows(x['json']['sites']), runs=[x['name']]))
            ran_names.append(x['name'])
    per_check[c] = dict(ev=ev, missing=missing, needed=needed, ran=ran_names)

out_rows = []
for it in items:
    c = it['check']
    r = inv[c]
    pc = per_check[c]
    q, unit = it['quoted'], it['unit']
    cov = 'complete' if not pc['missing'] else ('partial' if pc['ran'] or pc['ev'] else 'check only')
    row = dict(check=c, label=it['label'], quoted=q, unit=unit, kind=r['kind'], producers=r['producers'], coverage=cov, status='', runs=';'.join(sorted({n for e in pc['ev'] for n in e['runs']})),
               err='', err_result='', cond='', func='', where='', calls_audited='', margin='', verdict='', margin_result='', verdict_result='', err_fitted='', err_first='', err_last='', site_err_median='', site_err_p90='', site_err_last='', site_calls='',
               tol_rel='', tol_abs='', tol_func='', tol_margin='', tol_verdict='', note='')
    if c in TRANSCRIPTION:
        row.update(coverage='-', status='transcription', verdict='TRANSCRIPTION', note='the published side is a transcription from a paper, not computed: no float64 row')
        out_rows.append(row)
        continue
    evs = [e for e in pc['ev'] if e['err'] is not None]
    tols = [t for e in pc['ev'] for t in e['tol'] if t[0] is not None or t[1] is not None]
    if evs:
        w = max(evs, key=lambda e: e['err'])
        m = fa.margin(unit, q, w['err'])
        mr = fa.margin(unit, q, max(e['err_result'] for e in evs))
        row.update(status='audited', err=w['err'], err_result=w['err_result'], cond=w['cond'], func=w['func'], where=w['where'], calls_audited=sum(e['calls'] for e in evs), **w.get('extras', {}),
                   margin=m, verdict=fa.verdict(m), margin_result=mr, verdict_result=fa.verdict(mr))
        if q == 0:
            row['note'] = 'quoted value 0: u / (e |v|) is not defined'
    if tols:
        worst = None
        for tr, ta, func, where, ex in tols:
            cand = ([fa.margin(unit, q, tr)] if tr else []) + ([abs(unit) / ta] if ta else [])
            mg = min(cand) if cand else float('inf')
            if worst is None or mg < worst[0]:
                worst = (mg, tr, ta, func, where, ex)
        row.update(tol_rel=worst[1] if worst[1] is not None else '', tol_abs=worst[2] if worst[2] is not None else '', tol_func=f"{worst[3]} at {worst[4]}" + ('' if worst[5] else ' (default)'),
                   tol_margin=worst[0], tol_verdict=fa.verdict(worst[0]))
        if not row['status']:
            row.update(status='tolerance')
    if not row['status']:
        if cov == 'complete':
            row.update(status='audited, no float64 call', verdict='OK', note='the audited runs reached no routine of the list on the path (mpmath, flint, python or stored data)')
        elif r['kind'] == 'A':
            row.update(status='arithmetic', verdict='NO FLOAT64 ROW')
        else:
            row.update(status='not run', verdict='NOT RUN')
    if pc['missing']:
        row['note'] = (row['note'] + '; ' if row['note'] else '') + 'producer not run: ' + '; '.join(f"{p} ({why})" for p, why in pc['missing'])[:600]
    out_rows.append(row)

cols = list(out_rows[0].keys())
with open(out_p, 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    w.writerows(out_rows)

with open(scripts_p, 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['run', 'script', 'args', 'exit', 'seconds', 'valid', 'sites', 'calls_audited', 'tolerance_sites', 'worst_err', 'worst_cond', 'worst_func', 'worst_where', 'not_audited', 'why'])
    for n, x in sorted(runs.items()):
        j = x['json']
        sites = j['sites'] if j else []
        a = agg(sites)
        na = sum(v['count'] for v in j['skipped']) if j else ''
        w.writerow([n, x['script'], x['args'][:90], x['exit'], x['seconds'], x['valid'], sum(1 for s in sites if s.get('tol') is None), a[5], sum(1 for s in sites if s.get('tol') is not None),
                    a[0] if a[0] is not None else '', a[2] if a[2] is not None else '', a[3] or '', a[4] or '', na, x['why']])
print(len(out_rows), 'rows')
print('status', dict(Counter(r['status'] for r in out_rows)))
print('verdict', dict(Counter(r['verdict'] for r in out_rows)))
print('coverage', dict(Counter(r['coverage'] for r in out_rows)))
print('verdict vs result', dict(Counter(r['verdict_result'] for r in out_rows if r['status'] == 'audited')))
print('tolerance verdict', dict(Counter(r['tol_verdict'] for r in out_rows if r['tol_verdict'])))
print('checks per verdict', dict(Counter((r['check'], r['verdict']) for r in out_rows if r['verdict'] in ('BAD', 'WATCH')).most_common(30)))
