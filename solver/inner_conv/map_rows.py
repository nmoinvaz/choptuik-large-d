#!/usr/bin/env python3
"""map_rows.py: counts the verdicts of the rows in notes/ALL_HARMONICS_MAP.md section 2 and checks the numbers the Verdict quotes (#361).

    python3 solver/inner_conv/map_rows.py [notes/ALL_HARMONICS_MAP.md] [--mutate=drop]

A row is a table line of section 2 with five cells; its verdict is the first word of the fourth cell (SETTLED, STANDS, NEEDED or NC).
The Verdict says "Of the N rows below: a are SETTLED, b STANDS, c NEEDED and d NC"; exit 1 when the table does not give those numbers.
--mutate=drop leaves out the first row, so the check must then fail."""
import os
import re
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__)); a = [v for v in sys.argv[1:] if not v.startswith("--")]
path = a[0] if a else os.path.join(HERE, "..", "..", "notes", "ALL_HARMONICS_MAP.md"); text = open(path).read(); lines = text.split("\n"); on = False; rows = []
for l in lines:
    if l.startswith("## 2."): on = True
    elif l.startswith("## ") and on and not l.startswith("## 2."): on = False
    if on and l.startswith("| ") and not l.startswith("| #") and not l.startswith("|---"):
        cells = [x.strip() for x in re.split(r"(?<!\\)\|", l.strip().strip("|"))]
        if len(cells) >= 5: rows.append(cells[3].split()[0].strip("*"))
if "--mutate=drop" in sys.argv: rows = rows[1:]
c = Counter(rows); m = re.search(r"Of the (\d+) rows below: (\d+) are \*settled by A_all\.md\*, (\d+) are \*no longer needed.*?\*, (\d+) are \*still needed\* and (\d+) are \*not comparable\*", re.sub(r"\s+", " ", text))
print(f"{len(rows)} rows: " + ", ".join(f"{k} {c[k]}" for k in ("SETTLED", "STANDS", "NEEDED", "NC")))
if not m: print("the Verdict's sentence was not found"); sys.exit(1)
want = tuple(int(x) for x in m.groups()); got = (len(rows), c["SETTLED"], c["STANDS"], c["NEEDED"], c["NC"])
print("Verdict says", want, "table gives", got); sys.exit(0 if want == got else 1)
