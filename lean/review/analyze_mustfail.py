#!/usr/bin/env python3
"""Reads the output of `lean MustFail_*.lean` and reports each `wrong_` theorem without an error, and errors that are
not from a wrong statement (unknown identifier, parse error). Usage: analyze_mustfail.py FILE.lean LOG"""
import re, sys
src = open(sys.argv[1]).read().split("\n")
log = open(sys.argv[2]).read()
decl = [(i + 1, re.search(r"theorem (wrong_\S+)", l).group(1)) for i, l in enumerate(src) if re.match(r"(omit.*\n)?theorem wrong_", l) or l.startswith("theorem wrong_")]
errs = [(int(m.group(1)), m.group(3)) for m in re.finditer(r"MustFail_\w+\.lean:(\d+):(\d+): error: ([^\n]*)", log)]
errs = [(int(m.group(1)), m.group(3)) for m in re.finditer(r"\.lean:(\d+):(\d+): error: ([^\n]*)", log)]
bounds = [d[0] for d in decl] + [len(src) + 1]
cnt = {n: 0 for _, n in decl}
bad = []
for ln, msg in errs:
    for k, (s, n) in enumerate(decl):
        if s <= ln < bounds[k + 1]:
            cnt[n] += 1
            break
    if re.search(r"unknown (identifier|constant)|unexpected token|expected", msg, re.I) and "unknown" in msg.lower():
        bad.append((ln, msg))
zero = [n for n, c in cnt.items() if c == 0]
print(f"{len(decl)} wrong_ theorems, {len(errs)} errors, {len(zero)} without error, {len(bad)} suspicious")
for n in zero: print("NO ERROR:", n)
for b in bad[:20]: print("SUSPICIOUS:", b)
sys.exit(1 if zero or bad else 0)
