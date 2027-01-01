#!/usr/bin/env python3
"""one_strength_audit.py RAWFOLDER [--mutate=zeroside]: the side of the two final ends of every stored bisection of
one_strength.py in a raw folder (#1331, notes/WHICH_SOLUTION.md section 10).  one_strength_audit.py RUNFOLDER --ref=.0771
prints a table of the single runs of a folder: ending, peaks, side and held half echoes.

A log is a bisection when it holds a `ray:` or `fix J` line with the two ends `  lo` and `  hi` after it.  The side of an
end is the sign of its first peak that leaves the reference by more than 2 % (.0545 for solution 1's data, .0771 for
solution 2's), 0 for a run with no such peak; plain-pulse logs have no reference and take the ending word (collapse +1,
fade -1, anything else 0), since the flag of their time is not stored.  The column `limits` is the first rule of the
bisection, the first peak outside .02 to .1.  A bisection is void when the ends are not -1 and +1 by the first rule.  The self-check runs planted ends through the same functions and exits 1 on a wrong verdict;
--mutate=zeroside lets a side 0 count as the other side and must fail it."""
import re
import sys
from pathlib import Path

REF = {"s1_": .0545, "s2_": .0771}
BAND = .02


def parse_end(line):
    m = re.match(r"  (lo|hi) (?:\(side [-+]?\d\) )?(\w[\w ]*?\*?), (\d+) peaks, .*\| peaks (.*)", line)
    return None if not m else (m.group(1), m.group(2), [float(x) for x in m.group(4).split()])


def side(why, pk, ref):
    if ref is None:
        return {"collapse": 1, "fade": -1}.get(why, 0)
    for x in pk:
        if abs(x / ref - 1) > BAND:
            return 1 if x > ref else -1
    return 0


def held(pk, ref):
    return None if ref is None else next((k for k, x in enumerate(pk) if abs(x / ref - 1) > BAND), len(pk))


def limits(pk):
    for x in pk:
        if not .02 <= x <= .1:
            return 1 if x > .1 else -1
    return 0


def void(a, b, zero_is_other=False):
    ok = {a, b} == {-1, 1}
    if zero_is_other and 0 in (a, b) and (a, b) != (0, 0):
        ok = True
    return not ok


def audit(path, zero_is_other=False):
    text = Path(path).read_text().splitlines()
    head = next((x for x in text if x.startswith(("ray:", "fix J", "fix:", "no change", "fix: no"))), None)
    ends = {}
    for x in text:
        e = parse_end(x)
        if e:
            ends[e[0]] = e
    ref = next((v for k, v in REF.items() if k in Path(path).name), None)
    if "lo" not in ends or "hi" not in ends:
        return dict(head=head or "no final line", sides=None)
    s = [side(ends[k][1], ends[k][2], ref) for k in ("lo", "hi")]
    return dict(head=head, ends=ends, ref=ref, sides=s, old=[limits(ends[k][2]) for k in ("lo", "hi")],
                held=[held(ends[k][2], ref) for k in ("lo", "hi")],
                why=[ends[k][1] for k in ("lo", "hi")], void=void(*s, zero_is_other))


def selftest(zero_is_other):
    cases = [("fade", [.0545, .0545, .0400], "collapse", [.0545, .0560, .4], False),
             ("fade", [.0545, .0545, .0400], "steps", [.0545, .0545, .0546], True),
             ("collapse", [.0545, .0500, .4], "collapse", [.0545, .0480, .4], True),
             ("fade", [.0545, .0500], "collapse", [.0545, .0600], False)]
    ok = True
    for w1, p1, w2, p2, want in cases:
        got = void(side(w1, p1, .0545), side(w2, p2, .0545), zero_is_other)
        print(f"planted {w1}/{w2}: void {got}, want {want} {'PASS' if got == want else 'FAIL'}")
        ok &= got == want
    h = held([.0545, .0546, .0541, .0600, .0545], .0545)
    print(f"planted held {h}, want 3 {'PASS' if h == 3 else 'FAIL'}")
    return ok and h == 3


def qrange(text):
    """smallest and largest q measured from the last three crossings at each crossing from the third on (None if fewer than
    three; the crossings are printed to 9 digits, so gaps of 1e-6 and less are left out)"""
    m = re.search(r"^  crossings (.*)$", text, re.M)
    z = [float(x) for x in m.group(1).split()] if m else []
    q = [(z[i] - z[i - 1]) / (z[i - 1] - z[i - 2]) for i in range(2, len(z)) if z[i - 1] - z[i - 2] > 1e-6]
    return (min(q), max(q)) if q else None


def runs(folder, ref):
    """one row per single-run log: ending, peaks, side by the first leaving peak, side by the ending, held half echoes, and
    the range of the measured q (flagged when it leaves .15 to .40 and --q=auto would have clamped it)"""
    print("| run | ending | peaks | side first | side final | held | q measured |")
    print("|---|---|---|---|---|---|---|")
    for f in sorted(Path(folder).glob("*.log")):
        text = f.read_text()
        for line in text.splitlines():
            m = re.match(r"([\w ]+\*?), (\d+) peaks, .*\| echo ([^|]*)\| peaks (.*)", line)
            if m:
                pk = [float(x) for x in m.group(4).split()]
                qr = qrange(text)
                qs = "" if qr is None else f"{qr[0]:.3f} to {qr[1]:.3f}" + (" clamped" if qr[0] < .15 or qr[1] > .40 else "")
                print(f"| {f.stem} | {m.group(1)} | {' '.join(m.group(4).split())} | {side(m.group(1), pk, ref):+d} | "
                      f"{ {'collapse': 1, 'fade': -1}.get(m.group(1).strip(), 0):+d} | {held(pk, ref)} | {qs} |")
                break


def main(argv):
    zi = "--mutate=zeroside" in argv
    folders = [a for a in argv if not a.startswith("--")]
    ok = selftest(zi)
    ref = next((float(a[6:]) for a in argv if a.startswith("--ref=")), None)
    if ref and folders:
        runs(folders[0], ref)
        return 0 if ok else 1
    if not folders:
        return 0 if ok else 1
    print("| log | p | lo | hi | side lo | side hi | limits lo | limits hi | held lo | held hi | |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    n = nv = 0
    natural = lambda q: [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", str(q))]
    for folder in folders:
        root = Path(folder)
        for f in sorted((q for q in root.rglob("*.log") if q.relative_to(root).parts[0] != "in"), key=natural):
            text = f.read_text()
            if not re.search(r"^(ray:|fix J|fix:|no change)", text, re.M) and "  lo " not in text:
                continue
            a = audit(f, zi)
            rel = f.relative_to(root)
            if a["sides"] is None:
                print(f"| {rel} | | | | | | | | | | no ends: {(a['head'] or '')[:40]} |")
                continue
            n += 1
            nv += a["void"]
            m = re.search(r"p (\S+) width (\S+)", a["head"] or "")
            e = a["ends"]
            fmt = lambda k: f"{e[k][1]}, {len(e[k][2])} peaks"
            cell = lambda v: "" if v is None else str(v)
            p = f"{float(m.group(1)):.4g} (width {m.group(2)})" if m else ""
            print(f"| {rel} | {p} | {fmt('lo')} | {fmt('hi')} | {a['sides'][0]:+d} | {a['sides'][1]:+d} | "
                  f"{a['old'][0]:+d} | {a['old'][1]:+d} | {cell(a['held'][0])} | {cell(a['held'][1])} | "
                  f"{'**void**' if a['void'] else 'ok'} |")
    print(f"\n{n} bisections with two final ends, {nv} void")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
