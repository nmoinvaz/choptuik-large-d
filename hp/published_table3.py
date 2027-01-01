#!/usr/bin/env python3
"""Table 3 of F. Ecker, C. Ecker, D. Grumiller and T. Jechtl, arXiv:2602.10185, read from the text of the PDF into
data/published_table3_eegj.csv (D and Delta as printed: six decimals, nine near the maximum).

    python3 hp/published_table3.py PAPER.txt [--check] [--mutate=drop]

PAPER.txt is the PDF's text as pypdf extracts it. Every line of the table must give two entries, and there must be 258
with Delta between 2.4 and 3.5; otherwise it exits 1 and writes nothing. The check flag compares with the stored file instead
of writing. --mutate=drop removes one line and must exit 1.
"""
import re
import sys
from pathlib import Path

text = Path(sys.argv[1]).read_text(encoding="utf-8")
lines = [x.rstrip() for x in text[text.rfind("Table 3: Tabulated"):].splitlines() if re.match(r"^[345](\.\d+)?\s", x)]
if "--mutate=drop" in sys.argv: del lines[40]
rows, bad = {}, []
for x in lines:
    m = re.findall(r"(?:^| )([345](?:\.\d+)?) (\d\.\d{3}(?:\d+| \d{3})) (\(?0\.\d+(?: \d+)*\)?)(?= [345]|$)", x)
    if len(m) != 2: bad.append(x)
    rows |= {d: v.replace(" ", "") for d, v, _ in m}
ok = not bad and len(rows) == 258 and all(2.4 < float(v) < 3.5 for v in rows.values())
out = Path(__file__).parent / "data/published_table3_eegj.csv"
new = "# F. Ecker, C. Ecker, D. Grumiller, T. Jechtl, arXiv:2602.10185, Table 3 (Delta, as printed there).\nD,Delta\n"
new += "".join(f"{d},{rows[d]}\n" for d in sorted(rows, key=float))
if ok and "--check" in sys.argv: ok = out.read_text(encoding="utf-8") == new
elif ok: out.write_text(new, encoding="utf-8")
print(f"{len(lines)} lines, {len(rows)} rows, unread {bad[:2]}: {'PASS' if ok else 'FAIL'}")
sys.exit(not ok)
