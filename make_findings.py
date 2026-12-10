#!/usr/bin/env python3
"""The findings log: check findings.csv, render it in full as FINDINGS.md, and render its newest rows as the body of
the pinned findings issue.

    python3 make_findings.py check [--mutate=status|kind|superseded|id|stale]
    python3 make_findings.py write                    # FINDINGS.md from findings.csv; commit both together
    python3 make_findings.py issue > body.md          # the issue body (.github/workflows/findings_issue.yml edits
                                                      # issue 1151 with it on each push to main that changes the CSV)

check also fails when FINDINGS.md is not what write would make from findings.csv (stale: the file one line short).

findings.csv is the canonical list of what the project established or refuted, one plain sentence per row, with its
status word (AGENTS.md), its kind (discovery, result, negative, correction, retraction), its topic, the issues that
hold the work and up to three comment URLs. Numbers live in the files the issues name; the row only states them. A row
that a later one supersedes, corrects or retracts names that row in superseded_by and stays in the file. Findings that
rest on private correspondence or on another group's unpublished work are not kept here.
"""
import csv, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, 'findings.csv')
COLS = ['id', 'date', 'finding', 'status', 'kind', 'topic', 'issues', 'refs', 'superseded_by']
STATUS = {'proved', 'certified', 'checked symbolically', 'numerical evidence', 'conjecture', 'conditional', 'measured',
          'negative result', 'correction', 'retraction'}
KIND = ['discovery', 'result', 'negative', 'correction', 'retraction']
REPO = 'https://github.com/nmoinvaz/choptuik-large-d'
MD = os.path.join(HERE, 'FINDINGS.md')
ISSUE_ROWS = 20   # newest live rows in the issue; FINDINGS.md and the CSV hold all


def load():
    with open(CSV, newline='', encoding='utf-8') as fh:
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
        if not re.fullmatch(r'2026-\d\d-\d\d', r['date']):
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
    elif how == 'stale':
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


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'check'
    mut = next((a.split('=', 1)[1] for a in sys.argv[2:] if a.startswith('--mutate=')), None)
    rows = load()
    if cmd == 'check':
        if mut:
            rows = mutate(rows, mut)
        bad = check(rows)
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
        with open(MD, 'w', encoding='utf-8', newline='\n') as fh:
            fh.write(markdown(rows) + '\n')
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
