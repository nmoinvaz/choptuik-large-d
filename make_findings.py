#!/usr/bin/env python3
"""The findings log: check findings.csv, render it in full as FINDINGS.md, and render its newest rows as the body of
the pinned findings issue.

    python3 make_findings.py check [--mutate=status|kind|superseded|id|stale|ends]
    python3 make_findings.py write                    # FINDINGS.md from findings.csv; commit both together
    python3 make_findings.py issue > body.md          # the issue body (.github/workflows/findings_issue.yml edits
                                                      # issue 1151 with it on each push to main that changes the CSV)
    python3 make_findings.py add --finding=TEXT --status=WORD --kind=KIND --topic=TOPIC [--issues="#N #M"]
                                 [--refs="ENTRY; ENTRY"] [--raw=DIR]
    python3 make_findings.py selftest [--mutate=length|refs]

add appends one row to findings.csv and rewrites FINDINGS.md: the next free id, today's date in UTC (as date -u gives it),
the row written by csv.writer with the file's CRLF ending. It writes nothing and exits 1 when the finding is over 400
characters, when the row fails check, or when a refs entry is neither a URL nor a commit that resolves. refs entries are
separated by "; ", and each is one or more https URLs separated by spaces, or a commit: "HASH" or "main HASH" (a commit
of this repository), or "raw FOLDER HASH" (a commit of the raw-data clone, --raw, default ../choptuik-large-d-raw, or of the second one, --raw with a 2 at its end, whose
tree holds FOLDER), each optionally followed by a note in parentheses. selftest runs add on a copy of the files in a
temporary directory: a valid row must be appended as planted, and a 401-character finding and a refs entry that is no
commit must each be refused with the files unchanged. --mutate=length and --mutate=refs turn off one of those two guards,
and the selftest must then fail.

check also fails when FINDINGS.md is not what write would make from findings.csv (stale: the file one line short).

findings.csv is the canonical list of what the project established or refuted, one plain sentence per row, with its
status word (AGENTS.md), its kind (discovery, result, negative, correction, retraction), its topic, the issues that
hold the work and up to three comment URLs. Numbers live in the files the issues name; the row only states them. A row
that a later one supersedes, corrects or retracts names that row in superseded_by and stays in the file. Findings that
rest on private correspondence or on another group's unpublished work are not kept here.
"""
import csv, datetime, os, re, shutil, subprocess, sys, tempfile, urllib.parse

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, 'findings.csv')
COLS = ['id', 'date', 'finding', 'status', 'kind', 'topic', 'issues', 'refs', 'superseded_by']
STATUS = {'proved', 'certified', 'checked symbolically', 'numerical evidence', 'conjecture', 'conditional', 'measured',
          'negative result', 'correction', 'retraction'}
KIND = ['discovery', 'result', 'negative', 'correction', 'retraction']
REPO = 'https://github.com/nmoinvaz/choptuik-large-d'
MD = os.path.join(HERE, 'FINDINGS.md')
ISSUE_ROWS = 20   # newest live rows in the issue; FINDINGS.md and the CSV hold all


def load(path=CSV):
    with open(path, newline='', encoding='utf-8') as fh:
        r = csv.DictReader(fh)
        if r.fieldnames != COLS:
            sys.exit(f'findings.csv: columns {r.fieldnames}, expected {COLS}')
        return list(r)


def check(rows):
    bad = []
    ids = [r['id'] for r in rows]
    if len(set(ids)) != len(ids):
        bad.append('duplicate ids')
    idset = set(ids)
    for r in rows:
        if not re.fullmatch(r'F\d{3,4}', r['id']):
            bad.append(f"{r['id']}: id not F###")
        if not valid_date(r['date']):
            bad.append(f"{r['id']}: date {r['date']}")
        if r['status'] not in STATUS:
            bad.append(f"{r['id']}: status {r['status']!r}")
        if r['kind'] not in KIND:
            bad.append(f"{r['id']}: kind {r['kind']!r}")
        if not r['finding'].strip() or len(r['finding']) > 400:
            bad.append(f"{r['id']}: finding empty or over 400 characters")
        if r['issues'] and not re.fullmatch(r'#\d+( #\d+)*', r['issues']):
            bad.append(f"{r['id']}: issues {r['issues']!r}")
        if r['superseded_by'] and r['superseded_by'] not in idset:
            bad.append(f"{r['id']}: superseded_by {r['superseded_by']} is not a row")
        if r['superseded_by'] == r['id']:
            bad.append(f"{r['id']}: supersedes itself")
    return bad


def mutate(rows, how):
    rows = [dict(r) for r in rows]
    if how == 'status':
        rows[0]['status'] = 'probably true'
    elif how == 'kind':
        rows[0]['kind'] = 'insight'
    elif how == 'superseded':
        rows[0]['superseded_by'] = 'F9999'
    elif how == 'id':
        rows[1]['id'] = rows[0]['id']
    elif how in ('stale', 'ends'):
        pass
    else:
        sys.exit(f'unknown mutation {how}')
    return rows


def link(issues):
    return ' '.join(f'[{i}]({REPO}/issues/{i[1:]})' for i in issues.split()) if issues else ''


def cell(text):
    return text.replace('|', '\\|').replace('\n', ' ')


def markdown(rows):
    """FINDINGS.md: every row in full, the live ones by kind and newest first, then the superseded ones"""
    live = [r for r in rows if not r['superseded_by']]
    old = [r for r in rows if r['superseded_by']]
    n = {k: sum(r['kind'] == k for r in live) for k in KIND}
    out = ['# Findings', '',
           'What the project established, measured or refuted, one sentence each, newest first. This file is generated '
           'from [findings.csv](findings.csv) by `python3 make_findings.py write`; edit the CSV, not this file. Status '
           'words as in [AGENTS.md](AGENTS.md). Numbers live in the files of the issues named.', '',
           ' · '.join(f'{n[k]} {k}' for k in KIND if n[k]) + f' · {len(old)} superseded', '']
    for k in KIND:
        part = sorted((r for r in live if r['kind'] == k), key=lambda r: (r['date'], r['id']), reverse=True)
        if not part:
            continue
        out += [f'## {k.capitalize()}', '', '| id | date | finding | status | topic | issues |', '|---|---|---|---|---|---|']
        out += [f'| <a id="{r["id"].lower()}"></a>{r["id"]} | {r["date"]} | {cell(r["finding"])} | {r["status"]} | '
                f'{r["topic"]} | {link(r["issues"])} |' for r in part]
        out.append('')
    if old:
        out += ['## Superseded', '', 'Rows a later finding supersedes, corrects or retracts, kept as they were.', '',
                '| id | date | finding | superseded by | issues |', '|---|---|---|---|---|']
        out += [f'| <a id="{r["id"].lower()}"></a>{r["id"]} | {r["date"]} | {cell(r["finding"])} | '
                f'[{r["superseded_by"]}](#{r["superseded_by"].lower()}) | {link(r["issues"])} |'
                for r in sorted(old, key=lambda r: (r['date'], r['id']), reverse=True)]
        out.append('')
    return '\n'.join(out)


def issue_body(rows):
    live = [r for r in rows if not r['superseded_by']]
    old = [r for r in rows if r['superseded_by']]
    n = {k: sum(r['kind'] == k for r in live) for k in KIND}
    part = sorted(live, key=lambda r: (r['date'], r['id']), reverse=True)[:ISSUE_ROWS]
    out = [f'The project\'s {ISSUE_ROWS} newest findings. All {len(rows)}, in full and by kind, are in '
           f'[FINDINGS.md]({REPO}/blob/main/FINDINGS.md). This body is generated from '
           f'[`findings.csv`]({REPO}/blob/main/findings.csv) by `make_findings.py issue` on each push to main that '
           'changes it; edit the CSV, not this issue.', '',
           ' · '.join(f'{n[k]} {k}' for k in KIND if n[k]) + f' · {len(old)} superseded', '',
           '| id | date | kind | finding | status | issues |', '|---|---|---|---|---|---|']
    out += [f"| [{r['id']}]({REPO}/blob/main/FINDINGS.md#{r['id'].lower()}) | {r['date']} | {r['kind']} | "
            f"{cell(r['finding'])} | {r['status']} | {link(r['issues'])} |" for r in part]
    body = '\n'.join(out) + '\n'
    if len(body) > 65000:
        sys.exit(f'issue body {len(body)} characters, over GitHub\'s limit: lower ISSUE_ROWS')
    return body


GUARD_OFF = None       # selftest --mutate: 'length' or 'refs' turns that guard of add off
RAW = os.path.join(HERE, '..', 'choptuik-large-d-raw')
ADD_KEYS = ('finding', 'status', 'kind', 'topic', 'issues', 'refs')


def valid_date(s):
    """a calendar date YYYY-MM-DD from 2026 on"""
    try:
        return bool(re.fullmatch(r'\d{4}-\d\d-\d\d', s)) and datetime.date.fromisoformat(s).year >= 2026
    except ValueError:
        return False


def git_ok(repo, spec):
    return subprocess.run(['git', '-C', repo, 'cat-file', '-e', spec], capture_output=True).returncode == 0


def git_type(repo, spec):
    return subprocess.run(['git', '-C', repo, 'cat-file', '-t', spec], capture_output=True, text=True).stdout.strip()


def commit_in(repo, h):
    return bool(re.fullmatch(r'[0-9a-f]{7,40}', h)) and git_ok(repo, f'{h}^{{commit}}')


def split_refs(refs):
    """the entries of refs: split at each ; outside parentheses, so a note may hold one"""
    out, cur, depth = [], '', 0
    for ch in refs:
        depth += (ch == '(') - (ch == ')' and depth > 0)
        if ch == ';' and depth == 0:
            out.append(cur)
            cur = ''
        else:
            cur += ch
    return [e.strip() for e in out + [cur] if e.strip()]


def https_url(x):
    try:
        u = urllib.parse.urlsplit(x)
        return u.scheme == 'https' and bool(u.hostname) and not re.search(r'\s', x)
    except ValueError:      # a malformed host, such as https://[
        return False


def refs_problems(refs, raw=RAW):
    """the refs entries that are neither URLs nor commits that resolve: an entry is one or more https URLs with a host, or
    "HASH", "main HASH" (this repository) or "raw FOLDER HASH" (the raw-data clone, raw + "2" or raw + "3", its tree holding FOLDER), each with an
    optional note in parentheses at its end"""
    bad = []
    for e in split_refs(refs):
        w = re.sub(r'\s*\([^()]*\)$', '', e).split()
        if w and all(https_url(x) for x in w):
            continue
        if (len(w) == 1 and commit_in(HERE, w[0])) or (len(w) == 2 and w[0] == 'main' and commit_in(HERE, w[1])):
            continue
        if len(w) == 3 and w[0] == 'raw' and any(commit_in(r, w[2]) and git_type(r, f'{w[2]}:{w[1]}') == 'tree' for r in (raw, raw + '2', raw + '3')):
            continue
        bad.append(e)
    return bad


def write_md(rows, md=MD):
    with open(md, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(markdown(rows) + '\n')


def add(opts, path=CSV, md=MD, raw=RAW):
    """(id, problems): the row of opts appended to path with the next id and today's UTC date, and md rewritten from it.
    Nothing is written when there are problems: the row's check, a finding over 400 characters, a refs entry that is
    neither a URL nor a commit that resolves"""
    rows = load(path)
    nid = f"F{max(int(r['id'][1:]) for r in rows) + 1:03d}"
    row = dict(id=nid, date=datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d'),
               finding=opts.get('finding', '').strip(), status=opts.get('status', ''), kind=opts.get('kind', ''),
               topic=opts.get('topic', ''), issues=opts.get('issues', ''), refs=opts.get('refs', ''), superseded_by='')
    bad = check(rows + [row])
    if GUARD_OFF == 'length':
        bad = [b for b in bad if 'over 400' not in b]
    if not row['topic']:
        bad.append(f'{nid}: no topic')
    if GUARD_OFF != 'refs':
        bad += [f'{nid}: refs entry {e!r} is neither a URL nor a commit that resolves' for e in refs_problems(row['refs'], raw)]
    with open(path, 'rb') as fh:
        if fh.read()[-2:] != b'\r\n':
            bad.append(f'{path} does not end in CRLF')
    if bad:
        return nid, bad
    with open(path, 'a', newline='', encoding='utf-8') as fh:
        csv.writer(fh).writerow([row[c] for c in COLS])
    write_md(load(path), md)
    return nid, []


def selftest():
    """add on copies of findings.csv and FINDINGS.md in a temporary directory: a 401-character finding, a refs entry that
    is no commit, a URL with no host and one with a malformed host refused with the files unchanged, then a valid row, whose note holds a ;, appended
    as planted, dated the UTC day before or after the call. Then a raw entry naming a file refused and one naming a folder
    taken, and dates past 2026 valid. 0 when every case holds"""
    head = subprocess.run(['git', '-C', HERE, 'rev-parse', '--short=9', 'HEAD'], capture_output=True, text=True).stdout.strip()
    utc = lambda: datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d')
    good = dict(finding='A planted finding of the selftest.', status='numerical evidence', kind='result', topic='selftest',
                issues='#1151', refs=f'main {head} (make_findings.py; FINDINGS.md); {REPO}/issues/1151')
    ok = True
    with tempfile.TemporaryDirectory() as d:
        c, m = os.path.join(d, 'findings.csv'), os.path.join(d, 'FINDINGS.md')
        for what, opts in (('a 401-character finding', dict(good, finding='x' * 401)),
                           ('a refs entry that is no commit (43f19197)', dict(good, refs='43f19197')),
                           ('a URL with no host (https:///)', dict(good, refs='https:///')),
                           ('a URL with a malformed host (https://[)', dict(good, refs='https://['))):
            shutil.copy(CSV, c)
            shutil.copy(MD, m)
            nid, bad = add(opts, c, m)
            same = open(c, 'rb').read() == open(CSV, 'rb').read() and open(m, 'rb').read() == open(MD, 'rb').read()
            ok &= bool(bad) and same
            print(f"{'ok  ' if bad and same else 'FAIL'} {what} is refused and nothing written: "
                  f"{bad[-1] if bad else 'ACCEPTED as ' + nid}")
        shutil.copy(CSV, c)
        shutil.copy(MD, m)
        day0 = utc()
        nid, bad = add(good, c, m)
        today = utc()
        before, after = open(CSV, 'rb').read(), open(c, 'rb').read()
        rows, last = load(c), load(c)[-1]
        planted = (not bad and nid == f"F{max(int(r['id'][1:]) for r in load(CSV)) + 1:03d}" and last['id'] == nid
                   and last['date'] in (day0, today) and last['finding'] == good['finding'] and after.startswith(before)
                   and after[len(before):].endswith(b'\r\n') and after[len(before):].count(b'\r\n') == 1
                   and open(m, encoding='utf-8').read() == markdown(rows) + '\n')
        ok &= planted
        print(f"{'ok  ' if planted else 'FAIL'} a valid row is appended as {nid}, dated {last['date']}, CRLF, FINDINGS.md rewritten"
              + (f': {bad}' if bad else ''))
    # a raw entry names a folder: this repository stands in for the raw clone, where hp is a tree and README.md a file
    folder, blob = refs_problems(f'raw hp {head}', raw=HERE), refs_problems(f'raw README.md {head}', raw=HERE)
    dates = [valid_date(x) for x in ('2026-12-31', '2027-01-01', '2025-12-31', '2026-02-30', '2026-1-01')]
    ok &= not folder and bool(blob) and dates == [True, True, False, False, False]
    print(f"{'ok  ' if not folder and blob else 'FAIL'} a raw entry must name a folder: hp {'taken' if not folder else 'REFUSED'}, "
          f"README.md {'refused' if blob else 'TAKEN'}")
    print(f"{'ok  ' if dates == [True, True, False, False, False] else 'FAIL'} dates from 2026 on are valid, past 2026 too: {dates}")
    print(f"selftest: {'PASS' if ok else 'FAIL'}" + (f' (mutation {GUARD_OFF})' if GUARD_OFF else ''))
    return 0 if ok else 1


def main():
    global GUARD_OFF
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'check'
    mut = next((a.split('=', 1)[1] for a in sys.argv[2:] if a.startswith('--mutate=')), None)
    if cmd == 'selftest':
        if mut not in (None, 'length', 'refs'):
            sys.exit(f'unknown mutation {mut}')
        GUARD_OFF = mut
        sys.exit(selftest())
    if cmd == 'add':
        opts = dict(a[2:].split('=', 1) for a in sys.argv[2:] if a.startswith('--') and '=' in a)
        raw = opts.pop('raw', RAW)
        extra = [a for a in sys.argv[2:] if not (a.startswith('--') and '=' in a)] + [k for k in opts if k not in ADD_KEYS]
        if extra:
            print(f'FAIL unknown arguments {extra}; add takes --{", --".join(ADD_KEYS)} and --raw')
            sys.exit(1)
        nid, bad = add(opts, raw=raw)
        for b in bad:
            print('FAIL', b)
        if bad:
            print(f'{nid} not added: {len(bad)} problems, nothing written')
            sys.exit(1)
        print(f'added {nid}; wrote {MD}')
        return
    rows = load()
    if cmd == 'check':
        if mut:
            rows = mutate(rows, mut)
        bad = check(rows)
        with open(CSV, 'rb') as fh:
            data = fh.read()
        if mut == 'ends':
            data = data.replace(b'\r\n', b'\n', 1)
        if data.count(b'\n') != data.count(b'\r\n'):
            bad.append('findings.csv has a line that does not end in CRLF')
        if not bad:
            have = open(MD, encoding='utf-8').read() if os.path.exists(MD) else ''
            if mut == 'stale':
                have = have.rsplit('\n', 2)[0] + '\n'
            if have != markdown(rows) + '\n':
                bad.append('FINDINGS.md is stale: run make_findings.py write')
        for b in bad:
            print('FAIL', b)
        print(f'{len(rows)} rows, {len(bad)} problems' + (f' (mutation {mut})' if mut else ''))
        sys.exit(1 if bad else 0)
    if cmd == 'write':
        bad = check(rows)
        if bad:
            sys.exit('findings.csv fails its check; run make_findings.py check')
        write_md(rows)
        print(f'wrote {MD}: {len(rows)} rows')
        return
    if cmd == 'issue':
        bad = check(rows)
        if bad:
            sys.exit('findings.csv fails its check; run make_findings.py check')
        print(issue_body(rows))
        return
    sys.exit(__doc__)


if __name__ == '__main__':
    main()
