#!/usr/bin/env python3
"""Re-wrap over-long prose lines of the markdown notes at 120 characters (AGENTS.md, "Writing").

    python3 wrap_prose.py [--write] [--width 120] FILE ...        default: the markdown of DOCS
    python3 wrap_prose.py --since REV [--mutate=long] [FILE ...]
    python3 wrap_prose.py --selftest [--mutate=code]

Without --write it lists every prose line over the width and exits 1 if there is one. With --write it re-wraps only
the paragraphs that hold such a line, leaving every other line byte for byte. Left alone: fenced blocks (``` and
```math), indented code blocks (after a blank line, indented 4 spaces past the list item they sit in, if any), tables,
images, HTML, headings, lines with URLs and footnote definitions. Inline math $`...`$, code
`...` spans and links are never split across lines. Phrases that check_numbers.py pins must stay findable: its single-line string
literals are kept on one line, and a paragraph that contains one of its multi-line literals (a pin that encodes the
present line break) is not touched.

With --since it fails (exit 1) only when a file has more over-long prose lines than at git revision REV, and lists
those files: the older lines are a backlog that --write cannot always clear. --mutate=long adds one over-long line to
every file's count, so the check must then fail.

--selftest runs paragraphs() on a planted note whose prose, list item and list continuation are over-long and whose
indented code block is too; it passes when exactly the three prose lines are listed. --mutate=code turns the
code-block rule off, so the selftest must then fail."""
import ast
import glob
import os
import re
import subprocess
import sys
import textwrap

ROOT = os.path.dirname(os.path.abspath(__file__))
DOCS = ("*.md", "notes/*.md", "proof/*.md", "lean/*.md", "solver/**/*.md")
GENERATED = {"FINDINGS.md"}   # make_findings.py writes it
SPAN = re.compile(r"\$`.*?`\$|`[^`\n]*`|\[[^\]\n]*\]\([^)\n]*\)")   # math, code, links stay on one line
ITEM = re.compile(r"^(\s*)([-*]|\d+\.)\s+")
NB = "\x00"


def pins():
    """(single-line literals, multi-line literals) of check_numbers.py"""
    tree = ast.parse(open(os.path.join(ROOT, "check_numbers.py"), encoding="utf-8").read())
    lits = [n.value for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, str) and " " in n.value and len(n.value) >= 12]
    return [s for s in lits if "\n" not in s], [s for s in lits if "\n" in s]


def bare(line):
    """the line without its quote markers and indentation"""
    return re.sub(r"^(\s*>)+", "", line).lstrip()


def skip(line):
    s = bare(line)
    return (not s or s.startswith(("|", "![", "[![", "<", "#", "[^")) or "http" in line)


def paragraphs(lines, code_rule=True):
    """(start, end) of each prose paragraph, fences, indented code blocks and skipped lines excluded; a list item starts
    a paragraph"""
    out, fence, start, code, item = [], False, None, None, None
    for i, l in enumerate(lines + [""]):
        if bare(l).startswith("```"):
            fence = not fence
            if start is not None:
                out.append((start, i)); start = None
            continue
        ind = len(l) - len(l.lstrip(" "))
        if code is not None and not fence:
            if not l.strip() or ind >= code:
                continue
            code = None
        m = ITEM.match(l)
        if m:
            item = len(m.group(0))
        elif start is None and l.strip() and ind == 0:
            item = None
        # CommonMark: a code block cannot interrupt a paragraph, and inside a list item it is indented past the item's text
        if code_rule and not fence and start is None and l.strip() and not m and not l.startswith(">") and ind >= (item or 0) + 4:
            code = (item or 0) + 4
            continue
        if fence or skip(l):
            if start is not None:
                out.append((start, i)); start = None
            continue
        if start is None:
            start = i
        elif ITEM.match(l) or (l.startswith(">") != lines[start].startswith(">")) or (not l.startswith((" ", ">")) and lines[i - 1].startswith((" ", ">")) and ITEM.match(lines[start])):
            out.append((start, i)); start = i
    return out


def rewrap(block, width, protect):
    """block: the paragraph's lines; returns the re-wrapped lines"""
    first = block[0]
    quote = first.startswith(">")
    body = [l[1:].lstrip() if quote else l for l in block]
    m = ITEM.match(body[0])
    if m:
        head, cont = m.group(0), " " * len(m.group(0))
    else:
        ind = re.match(r"\s*", body[0]).group(0)
        head, cont = ind, ind
    text = " ".join([body[0][len(head):].strip()] + [l.strip() for l in body[1:]])
    for s in SPAN.findall(text):
        text = text.replace(s, s.replace(" ", NB))
    for p in protect:
        if p in text:
            text = text.replace(p, p.replace(" ", NB))
    pre = "> " if quote else ""
    w = width - len(pre)
    out = textwrap.wrap(text, width=w, initial_indent=head, subsequent_indent=cont, break_long_words=False, break_on_hyphens=False)
    return [pre + l.replace(NB, " ") for l in out]


def long_lines(lines, width, code_rule=True):
    return [(a + k + 1, len(l)) for a, b in paragraphs(lines, code_rule) for k, l in enumerate(lines[a:b]) if len(l) > width]


def grown(files, width, rev, mutate=False):
    """(file, count at rev, count now) for each file with more over-long prose lines than at rev"""
    out = []
    for f in files:
        rel = os.path.relpath(f, ROOT).replace(os.sep, "/")
        r = subprocess.run(["git", "-C", ROOT, "show", f"{rev}:{rel}"], capture_output=True, encoding="utf-8")
        before = len(long_lines(r.stdout.split("\n"), width)) if r.returncode == 0 else 0
        now = len(long_lines(open(f, encoding="utf-8").read().split("\n"), width)) + (1 if mutate else 0)
        if now > before:
            out.append((rel, before, now))
    return out


SAMPLE = ["Prose " + "word " * 30, "", "    cd lean && python3 check.py  " + "# a comment " * 12, "    second command",
          "", "- item " + "text " * 30, "", "  continuation " + "more " * 30, "", "Closing line."]


def selftest(mutate):
    found = [k for k, _ in long_lines(SAMPLE, 120, mutate != "code")]
    ok = found == [1, 6, 8]
    print(f"selftest: over-long prose lines {found}, expected [1, 6, 8]: {'PASS' if ok else 'FAIL'}"
          + (f" (control {mutate})" if mutate else ""))
    sys.exit(0 if ok else 1)


def main():
    args = sys.argv[1:]
    if "--selftest" in args:
        selftest(next((a.split("=", 1)[1] for a in args if a.startswith("--mutate=")), ""))
    write = "--write" in args
    width = 120
    if "--width" in args:
        i = args.index("--width"); width = int(args[i + 1]); del args[i:i + 2]
    rev = None
    if "--since" in args:
        i = args.index("--since"); rev = args[i + 1]; del args[i:i + 2]
    files = [a for a in args if not a.startswith("--")] or sorted({f for g in DOCS for f in glob.glob(os.path.join(ROOT, g), recursive=True)
                                                          if os.path.relpath(f, ROOT) not in GENERATED})
    if rev is not None:
        out = grown(files, width, rev, mutate="--mutate=long" in args)
        for rel, before, now in out:
            print(f"{rel}: {now} prose lines over {width}, {before} at {rev}")
        print(f"{len(out)} of {len(files)} files gained prose lines over {width} since {rev}")
        sys.exit(1 if out else 0)
    single, multi = pins()
    n_long, n_wrapped, n_kept = 0, 0, 0
    for f in files:
        text = open(f, encoding="utf-8").read()
        lines = text.split("\n")
        new = list(lines)
        shift = 0
        for a, b in paragraphs(lines):
            block = lines[a:b]
            if max(len(l) for l in block) <= width:
                continue
            n_long += sum(len(l) > width for l in block)
            if not write:
                for k, l in enumerate(block):
                    if len(l) > width:
                        print(f"{os.path.relpath(f, ROOT)}:{a + k + 1}: {len(l)}")
                continue
            joined = "\n".join(block)
            if any(p in joined or p in "\n".join(lines[max(0, a - 1):b + 1]) for p in multi):
                n_kept += 1
                continue
            rep = rewrap(block, width, single)
            new[a + shift:b + shift] = rep
            shift += len(rep) - (b - a)
            n_wrapped += 1
        if write and new != lines:
            open(f, "w", encoding="utf-8").write("\n".join(new))
    if write:
        print(f"{n_wrapped} paragraphs re-wrapped, {n_kept} left for their multi-line pins")
    else:
        print(f"{n_long} prose lines over {width}")
        sys.exit(1 if n_long else 0)


if __name__ == "__main__":
    main()
