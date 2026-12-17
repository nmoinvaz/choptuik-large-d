"""compare.py <dir> <tag a> <tag b>: diff two runs of run.sh, printed output and logged values, exit 1 on any difference.

Compared: stdout (<tag>.out) without check_numbers' line naming mpmath's backend, the values log (<tag>.values), stderr
(<tag>.err) without the lines of /usr/bin/time -l, and the exit status (<tag>.rc). Lines are compared as text, so a
one-ulp change in a value's repr is a difference.
"""
import difflib
import os
import re
import sys

d, a, b = sys.argv[1:4]
TIME = re.compile(r"^\s*(\d+\.\d+ real\s|\d+\s{2,}\S.*$|\d+\s+\w[\w ()-]*$)")   # /usr/bin/time -l's summary lines
BACKEND = re.compile(r"^mpmath \S+, backend \S+$")                              # check_numbers.main's first line


def lines(tag, ext):
    p = os.path.join(d, f"{tag}.{ext}")
    if not os.path.exists(p):
        return None
    out = open(p, encoding="utf-8", errors="replace").read().splitlines()
    drop = TIME if ext == "err" else BACKEND if ext == "out" else None
    return [x for x in out if not drop.match(x)] if drop else out


n_diff = 0
for ext in ("rc", "out", "values", "err"):
    la, lb = lines(a, ext), lines(b, ext)
    if la is None or lb is None:
        print(f"{ext:6s} missing in {'a' if la is None else 'b'}")
        n_diff += 1
        continue
    diff = [x for x in difflib.unified_diff(la, lb, f"{a}.{ext}", f"{b}.{ext}", n=0, lineterm="")]
    changed = sum(1 for x in diff if x.startswith(("+", "-")) and not x.startswith(("+++", "---")))
    print(f"{ext:6s} {len(la)} vs {len(lb)} lines: {'identical' if not diff else f'{changed} changed lines'}")
    for x in diff[:12]:
        print("   " + x[:300])
    n_diff += bool(diff)
print(f"compare {a} {b}: {'IDENTICAL' if not n_diff else 'DIFFERENT'}")
sys.exit(1 if n_diff else 0)
