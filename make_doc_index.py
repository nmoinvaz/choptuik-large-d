#!/usr/bin/env python3
"""The notes' index (notes/README.md) and SOFTWARE.md's list of code folders, both generated from the tree.

    python3 make_doc_index.py write
    python3 make_doc_index.py check [--mutate=note|folder|title]

write rewrites notes/README.md, one row per note with its title, and the part of SOFTWARE.md between the folders
markers, one row per folder with tracked Python or Rust code. A folder's line is the title of its README.md, else the
first sentence of the docstring of its __init__.py, else that of its first script (by name) that has one, else the
//! lines of its lib.rs, mod.rs or main.rs.
check exits 1 when either file is not what write would make, or when a note has no "# " title. --mutate=note drops a
note from the scan, --mutate=folder drops a folder, and --mutate=title blanks the first note's title; each must fail.
"""
import ast
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
INDEX = os.path.join("notes", "README.md")
SOFTWARE = "SOFTWARE.md"
BEGIN, END = "<!-- folders: make_doc_index.py write -->", "<!-- /folders -->"
HEAD = """# Notes

One row per note, with its title. `python3 make_doc_index.py write` makes this file from the notes, and
`make_doc_index.py check` fails when it is out of date.

| note | title |
|---|---|
"""


def cell(text):
    return text.replace("|", "\\|").strip()


def title(path):
    """the note's first "# " heading, without a leading "NAME: " that repeats the file name"""
    for line in open(path, encoding="utf-8"):
        if line.startswith("# "):
            t = line[2:].strip()
            stem = os.path.splitext(os.path.basename(path))[0]
            return t[len(stem) + 1:].strip() if t.startswith(stem + ":") else t
    return ""


def tracked(*patterns):
    out = subprocess.run(["git", "-C", ROOT, "ls-files", *patterns], capture_output=True, encoding="utf-8").stdout
    return out.split()


def first_line(doc):
    line = doc.strip().split("\n\n")[0].replace("\n", " ")
    m = re.match(r"(.+?\.)(\s|$)", line)
    s = m.group(1) if m and len(m.group(1)) >= 20 else line
    return s if len(s) <= 160 else s[:s.rfind(" ", 0, 158)] + " …"


def docstring(path):
    try:
        return ast.get_docstring(ast.parse(open(os.path.join(ROOT, path), encoding="utf-8").read())) or ""
    except (SyntaxError, UnicodeDecodeError, ValueError):
        return ""


def folder_line(d, scripts):
    readme = os.path.join(ROOT, d, "README.md")
    if os.path.exists(readme):
        t = title(readme)
        if t:
            return t
    init = os.path.join(d, "__init__.py")
    for f in ([init] if init in scripts else []) + sorted(scripts):
        if f.endswith(".py"):
            doc = docstring(f)
            if doc:
                return first_line(doc)
    for name in ("lib.rs", "mod.rs", "main.rs"):
        f = os.path.join(ROOT, d, name)
        if os.path.exists(f):
            doc = "\n".join(l[3:].strip() for l in open(f, encoding="utf-8") if l.startswith("//!"))
            if doc:
                return first_line(doc)
    return ""


def notes_index(mutate=None):
    names = sorted(f for f in os.listdir(os.path.join(ROOT, "notes")) if f.endswith(".md") and f != "README.md")
    if mutate == "note":
        names = names[1:]
    rows, untitled = [], []
    for i, n in enumerate(names):
        t = "" if (mutate == "title" and i == 0) else title(os.path.join(ROOT, "notes", n))
        if not t:
            untitled.append(n)
        rows.append(f"| [{n}]({n}) | {cell(t)} |\n")
    return HEAD + "".join(rows), untitled


def folders_block(mutate=None):
    by = {}
    for f in tracked("*.py", "*.rs"):
        d = os.path.dirname(f)
        if d:
            by.setdefault(d, []).append(f)
    names = sorted(by)
    if mutate == "folder":
        names = names[1:]
    rows = [f"| `{d}/` | {len(by[d])} | {cell(folder_line(d, by[d]))} |\n" for d in names]
    return ("\n<details>\n<summary>Every folder with code, and what its README or first docstring says</summary>\n\n"
            "| folder | files | what it holds |\n|---|---|---|\n" + "".join(rows) + "\n</details>\n")


def software_with(block):
    s = open(os.path.join(ROOT, SOFTWARE), encoding="utf-8").read()
    i, j = s.index(BEGIN) + len(BEGIN), s.index(END)
    return s[:i] + "\n" + block + s[j:]


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    mut = next((a.split("=", 1)[1] for a in sys.argv[2:] if a.startswith("--mutate=")), None)
    index, untitled = notes_index(mut)
    software = software_with(folders_block(mut))
    if cmd == "write":
        open(os.path.join(ROOT, INDEX), "w", encoding="utf-8").write(index)
        open(os.path.join(ROOT, SOFTWARE), "w", encoding="utf-8").write(software)
        print(f"wrote {INDEX} ({index.count(chr(10)) - HEAD.count(chr(10))} notes) and {SOFTWARE}'s folder list")
        return 0
    bad = []
    if untitled:
        bad.append(f"notes without a '# ' title: {', '.join(untitled)}")
    path = os.path.join(ROOT, INDEX)
    if not os.path.exists(path) or open(path, encoding="utf-8").read() != index:
        bad.append(f"{INDEX} is stale: run make_doc_index.py write")
    if open(os.path.join(ROOT, SOFTWARE), encoding="utf-8").read() != software:
        bad.append(f"{SOFTWARE}'s folder list is stale: run make_doc_index.py write")
    for b in bad:
        print("FAIL", b)
    print("check: " + ("fail" if bad else "pass"))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
