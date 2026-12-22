#!/usr/bin/env python3
"""Inventory and lint of the raw-type files (*.npz, *.log, *.jsonl) tracked in this repository (#1318).

Raw output belongs in the raw-data repository (AGENTS.md). Files added before RAW_START stay (class old); a later
file stays only on the allowlist data/raw_type_allow.csv (path, class, reader, reason).

  raw_type_files.py check [--mutate=new|gone]   exit 1 on a tracked file off the list, or a listed file that is gone
  raw_type_files.py inventory --out=CSV         class of every tracked file, from the files that name it
  raw_type_files.py moved --inventory=CSV --out=CSV [--ref=REF]
                                                the inventory rows whose path is no longer tracked, with the
                                                sha256 of the file at REF

Classes, by the strongest file that names the file (by path, base name, or a glob or f-string pattern that matches):
  ci       a script that CI runs (a workflow, check_numbers.py and what they import or call) names it in code
  read     another script names it in code (a string that is not a docstring or a comment)
  cited    only prose names it: a .md or .txt file, a docstring, a comment, a table
  unnamed  nothing names it
  old      added before RAW_START
A pattern that is only a suffix (`*.log`, `".npz"`) names no file by itself: inventory lists those in <out>_weak.csv, to
be read by hand. Scripts that only write the files they name (HAND_WRITE) count as prose.
  raw_type_files.py allow --inventory=CSV       write the allowlist of the files that are tracked now
Standard library only.
"""
import argparse
import ast
import csv
import hashlib
import io
import re
import subprocess
import sys
import tokenize
from collections import defaultdict

RAW_START = "2026-10-27"
EXTS = (".npz", ".log", ".jsonl")
ALLOW = "data/raw_type_allow.csv"
STAY = ("old", "ci", "read")  # classes that stay; cited and unnamed move to the raw-data repository
DATA_EXT = {".csv", ".json"}
SKIP_REFERRER = {ALLOW}
BINARY_EXT = {".npy", ".pdf", ".pkl", ".png", ".gz", ".zip", ".npz", ".log", ".jsonl", ".out", ".done"}
TOKEN = re.compile(r"[\w./\-*?\[\]{}%$~+]*\.(?:npz|log|jsonl)(?![\w])")

# Scripts that only write the raw-type files they name, by hand-reading each: their mentions count as prose (a rerun
# makes the file again, so a missing one breaks nothing).
HAND_WRITE = {
    "solver/proof/review_p2b/run_p2b.sh": "redirects each run's output into p2b_*.log; reads none of them",
    "solver/proof/review_p2b/p2b_atoms_cmp.py": "opens p2b_atoms_cmp.log for writing only",
}

# Why a file that names a stayer is left, by the script that names it (inventory `reason` column).
STAY_WHY = {
    "check_numbers.py": "check_numbers.py opens it in CI without the raw clone",
    "solver/proof/step5_inventory.py": "a declared output of a step5 step (step5_inventory.py, run by CI's step5 "
                                       "subset and compared by step5_compare.py): left, not read by CI",
    "hp/export_lowD.py": "hp/export_lowD.py reads it in CI (lint.yml)",
    "hp/lowD_dd.py": "hp/lowD_dd.py and highm_check.py read it from hp/data/lowD_states (CI's highm checks)",
    "hp/plan_split.py": "plan_split.py posthoc reads it with its plan_split_D*.json from one --dir; moving only the "
                        "npz splits that directory",
    "solver/proof/graph_d2_range.py": "graph_d2_range.py reads the logs of 8 boxes from solver/proof/logs with no "
                                      "path argument, and its footnote names the rest",
    "solver/inner_amp/planted_k": "planted_kNN.py writes and reads its stored results beside itself, and "
                                  "quotes them in the planted-selection notes",
}


def git(*args, text=True, check=True):
    r = subprocess.run(["git", *args], capture_output=True, check=check)
    return r.stdout.decode("utf-8", "replace") if text else r.stdout


def tracked(ref=None):
    out = git("ls-tree", "-r", "-z", "--name-only", ref) if ref else git("ls-files", "-z")
    return [p for p in out.split("\0") if p]


def is_raw_type(p):
    return p.endswith(EXTS)


# ---------------------------------------------------------------------------------------------------------------
# when each file was added
# ---------------------------------------------------------------------------------------------------------------
def added_commits(paths):
    """Path -> (commit, author date) of the commit that added it, following renames (one pass of git log)."""
    want = set(paths)
    out = git("log", "--topo-order", "--reverse", "-M", "--name-status", "-z", "--format=%x01%H %as%x02",
              "--", "*.npz", "*.log", "*.jsonl")
    first = {}
    cur = None
    for rec in out.split("\x01"):
        if not rec:
            continue
        head, _, body = rec.partition("\x02")
        cur = tuple(head.split())
        f = [x for x in body.split("\0") if x != "" and x != "\n"]
        i = 0
        while i < len(f):
            st = f[i].strip()
            if st[:1] in ("R", "C"):
                old, new = f[i + 1], f[i + 2]
                i += 3
                if st[0] == "R":
                    first[new] = first.pop(old, cur)
                else:
                    first[new] = cur
            else:
                p = f[i + 1]
                i += 2
                if st == "A":
                    first[p] = cur
                elif st == "D":
                    first.pop(p, None)
    miss = [p for p in want if p not in first]
    for p in miss:  # a path git log -M did not show as added: ask for it alone
        o = git("log", "--diff-filter=A", "-1", "--format=%H %as", "--", p).split()
        first[p] = tuple(o) if o else ("?", "?")
    return {p: first[p] for p in want}


# ---------------------------------------------------------------------------------------------------------------
# what names each file
# ---------------------------------------------------------------------------------------------------------------
def py_strings(text):
    """(code string templates, prose text, imported or named module stems) of a Python source."""
    code, prose, mods = [], [], set()
    try:
        tree = ast.parse(text)
    except (SyntaxError, ValueError):
        return [text], "", set()
    bare = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.Expr) and isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
            bare.add(id(n.value))
            prose.append(n.value.value)
        elif isinstance(n, ast.Import):
            mods.update(a.name.split(".")[0] for a in n.names)
            mods.update(a.name.split(".")[-1] for a in n.names)
        elif isinstance(n, ast.ImportFrom) and n.module:
            mods.add(n.module.split(".")[0])
            mods.add(n.module.split(".")[-1])
            mods.update(a.name for a in n.names)
    inner = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.JoinedStr):
            for v in n.values:
                inner.add(id(v))
                if isinstance(v, ast.FormattedValue) and isinstance(v.format_spec, ast.JoinedStr):
                    inner.add(id(v.format_spec))
    for n in ast.walk(tree):
        if isinstance(n, ast.JoinedStr) and id(n) not in inner:
            code.append("".join(v.value if isinstance(v, ast.Constant) else "{}" for v in n.values))
        elif isinstance(n, ast.Constant) and isinstance(n.value, str) and id(n) not in bare and id(n) not in inner:
            code.append(n.value)
    try:
        for t in tokenize.generate_tokens(io.StringIO(text).readline):
            if t.type == tokenize.COMMENT:
                prose.append(t.string)
    except (tokenize.TokenError, IndentationError, SyntaxError):
        pass
    return code, "\n".join(prose), mods


def line_split(text, ext):
    """Code and comment text of a shell, YAML, TOML, Rust or C source, by line."""
    marks = ("//",) if ext in (".rs", ".cpp", ".metal", ".h") else ("#",)
    code, prose = [], []
    for ln in text.splitlines():
        s = ln.strip()
        (prose if s.startswith(marks) else code).append(ln)
    return ["\n".join(code)], "\n".join(prose)


def read_text(p):
    try:
        with open(p, "rb") as f:
            b = f.read()
    except OSError:
        return None
    if b"\0" in b[:8192]:
        return None
    return b.decode("utf-8", "replace")


class Referrer:
    def __init__(self, path, text):
        self.path = path
        self.dir = path.rsplit("/", 1)[0] if "/" in path else ""
        ext = "." + path.rsplit(".", 1)[-1] if "." in path.rsplit("/", 1)[-1] else ""
        self.ext = ext
        self.mods = set()
        self.is_script = ext in (".py", ".sh", ".yml", ".yaml", ".rs", ".cpp", ".toml", ".metal")
        if ext == ".py":
            self.code, self.prose, self.mods = py_strings(text)
        elif self.is_script:
            self.code, self.prose = line_split(text, ext)
        elif ext in DATA_EXT:
            self.code, self.prose = [], ""
        else:
            self.code, self.prose = [], text
        self.data = text if ext in DATA_EXT else ""

    def kinds(self):
        yield "code", "\n".join(self.code)
        yield "prose", self.prose
        yield "data", self.data


def glob_re(s):
    """Regex source of a glob or template: * ? [..] {..} %s are wildcards."""
    out, i = [], 0
    while i < len(s):
        c = s[i]
        if c == "*":
            out.append("[^/]*")
        elif c == "?":
            out.append("[^/]")
        elif c == "{":
            j = s.find("}", i)
            j = len(s) - 1 if j < 0 else j
            out.append(".*")
            i = j
        elif c == "%":
            m = re.match(r"%[-0-9.]*[sdfgeixXr]", s[i:])
            if m:
                out.append(".*")
                i += m.end() - 1
            else:
                out.append("%")
        elif c == "[":
            j = s.find("]", i)
            if j < 0:
                out.append(re.escape(c))
            else:
                out.append(s[i:j + 1])
                i = j
        else:
            out.append(re.escape(c))
        i += 1
    return "".join(out)


def literal_len(b):
    """Characters of a base name that are neither wildcards nor its extension."""
    stem = b[: b.rfind(".")] if "." in b else b
    stem = re.sub(r"\{[^}]*\}|%[-0-9.]*[sdfgeixXr]|\[[^\]]*\]|[*?{}]", "", stem)
    return len(stem)


def is_pattern(b):
    return bool(re.search(r"[*?{}\[\]]|%[-0-9.]*[sdfgeixXr]", b))


def ancestors(d):
    parts = d.split("/") if d else []
    return ["/".join(parts[:i]) for i in range(len(parts), -1, -1)]


class Index:
    def __init__(self, files):
        self.files = files
        self.by_base = defaultdict(list)
        for p in files:
            self.by_base[p.rsplit("/", 1)[-1]].append(p)
        self.dirs = defaultdict(list)
        for p in files:
            self.dirs[p.rsplit("/", 1)[0] if "/" in p else ""].append(p)

    def match(self, token, ref_dir):
        """(strong matches, weak) of a path, base name or pattern token."""
        token = token.lstrip("./") if token.startswith("./") else token
        dpart, _, bpart = token.rpartition("/")
        dpart = re.sub(r"^(\.\./)+", "", dpart)
        if not is_pattern(bpart):
            c = self.by_base.get(bpart, [])
            if dpart and not is_pattern(dpart):
                n = [p for p in c if p.rsplit("/", 1)[0].endswith(dpart)]
                c = n or c
            elif dpart:
                rx = re.compile(r"(^|/)" + glob_re(dpart) + "$")
                n = [p for p in c if rx.search(p.rsplit("/", 1)[0])]
                c = n or c
            return list(c), None
        rb = re.compile(glob_re(bpart))
        cand = [p for b, ps in self.by_base.items() if rb.fullmatch(b) for p in ps]
        weak = literal_len(bpart) < 3
        if dpart:
            if is_pattern(dpart):
                rd = re.compile(r"(^|/)" + glob_re(dpart) + "$")
                cand = [p for p in cand if rd.search(p.rsplit("/", 1)[0])]
            else:
                ok = {(a + "/" + dpart).strip("/") for a in ancestors(ref_dir)}
                cand = [p for p in cand if p.rsplit("/", 1)[0] in ok]
            if literal_len(dpart.replace("/", "")) < 3 or re.fullmatch(r"[\w]*\{[^}]*\}[\w]*", dpart):
                weak = True
        return (None, cand) if weak else (cand, None)


def scan(raw, others):
    """For each raw-type path: {referrer: set(kinds)}, and the weak sites."""
    idx = Index(raw)
    named = defaultdict(lambda: defaultdict(set))
    weak = []
    for r in others:
        for kind, text in r.kinds():
            if not text:
                continue
            if r.path in HAND_WRITE and kind == "code":
                kind = "prose"
            for m in TOKEN.finditer(text):
                tok = m.group(0)
                if tok.startswith(".") and "/" not in tok and tok.count(".") == 1:
                    weak.append((r.path, tok, kind))
                    continue
                s, w = idx.match(tok, r.dir)
                if s:
                    for p in s:
                        named[p][r.path].add(kind)
                elif w is not None:
                    weak.append((r.path, tok, kind))
    return named, weak


# Scripts that build names the scan cannot read (f-strings over loops): (script, directory its names are relative
# to, Python that prints them one per line, run with the directory first on sys.path). Inventory only.
EXPAND = {
    "solver/proof/step5_inventory.py": ("solver/proof",
                                        "import step5_inventory as I; print('\\n'.join(I.outputs(None)))"),
}


def expanded(raw):
    out = defaultdict(set)
    for ref, (d, code) in EXPAND.items():
        r = subprocess.run([sys.executable, "-I", "-c", "import sys; sys.path.insert(0, '.'); " + code],
                           cwd=d, capture_output=True, text=True)
        if r.returncode:
            raise SystemExit(f"expansion of {ref} failed: {r.stderr[-300:]}")
        for n in r.stdout.split():
            p = f"{d}/{n}"
            if p in raw:
                out[p].add(ref)
    return out


def ci_scripts(others):
    """Scripts CI runs: those a workflow names, check_numbers.py, and what they import, transitively. A script that only
    names another one in a string (check_la_sites.py scans scripts' source) does not run it."""
    py = {r.path: r for r in others if r.ext == ".py"}
    by_stem = defaultdict(list)
    for p in py:
        by_stem[p.rsplit("/", 1)[-1][:-3]].append(p)
    roots = {"check_numbers.py"}
    for r in others:
        if r.path.startswith(".github/workflows/") and r.ext in (".yml", ".yaml"):
            for m in re.finditer(r"[\w./\-]+\.py\b", "\n".join(r.code)):
                roots.add(m.group(0))
    todo = []
    for tok in roots:
        todo += by_stem.get(tok.rsplit("/", 1)[-1][:-3], [])
    for p in list(todo):  # what a root runs by name
        for s_ in py[p].code if p == "check_numbers.py" else ():
            for m in re.finditer(r"[\w./\-]+\.py\b", s_):
                todo += by_stem.get(m.group(0)[:-3].rsplit("/", 1)[-1], [])
    seen = set()
    while todo:
        p = todo.pop()
        if p in seen:
            continue
        seen.add(p)
        for n in py[p].mods:
            todo += [q for q in by_stem.get(n, []) if q not in seen]
    return seen | {r.path for r in others if r.path.startswith(".github/workflows/")}


def inventory():
    files = tracked()
    raw = [p for p in files if is_raw_type(p)]
    others = []
    for p in files:
        if is_raw_type(p) or p in SKIP_REFERRER or p.endswith(".gitignore"):
            continue
        if "." + p.rsplit(".", 1)[-1] in BINARY_EXT:
            continue
        t = read_text(p)
        if t is not None:
            others.append(Referrer(p, t))
    named, weak = scan(raw, others)
    rawset = set(raw)
    for p, refs in expanded(rawset).items():
        for q in refs:
            named[p][q].add("code")
    ci = ci_scripts(others)
    adds = added_commits(raw)
    rows = []
    for p in sorted(raw):
        c, d = adds[p]
        refs = named.get(p, {})
        in_ci = sorted(q for q, k in refs.items() if q in ci and "code" in k)
        in_code = sorted(q for q, k in refs.items() if "code" in k)
        in_prose = sorted(q for q, k in refs.items() if "code" not in k)
        if d < RAW_START:
            cls = "old"
        elif in_ci:
            cls = "ci"
        elif in_code:
            cls = "read"
        elif in_prose:
            cls = "cited"
        else:
            cls = "unnamed"
        rows.append(dict(path=p, size=blob_size(p), class_=cls, commit=c[:8], date=d,
                         code=";".join(in_ci or in_code), prose=";".join(in_prose)))
    return rows, weak


def blob_size(p):
    return int(git("cat-file", "-s", "HEAD:" + p).strip())


# ---------------------------------------------------------------------------------------------------------------
# the lint
# ---------------------------------------------------------------------------------------------------------------
def load_allow(path=ALLOW):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def check(mutate=None):
    trk = {p for p in tracked() if is_raw_type(p)}
    rows = load_allow()
    if mutate == "new":  # a tracked file the list does not have
        trk.add("solver/zz_planted_raw.npz")
    if mutate == "gone":  # a listed file that is not tracked
        rows.append({"path": "solver/zz_planted_gone.log", "class": "old", "reader": "", "reason": "planted"})
    allow = {r["path"] for r in rows}
    bad = 0
    for p in sorted(trk - allow):
        print(f"NOT ON THE ALLOWLIST: {p}")
        bad += 1
    for p in sorted(allow - trk):
        print(f"ALLOWLISTED BUT NOT TRACKED: {p}")
        bad += 1
    for r in rows:
        if r["class"] not in STAY or not r["reason"].strip():
            print(f"BAD ROW: {r['path']} (class {r['class']!r}, reason {r['reason']!r})")
            bad += 1
    if len(rows) != len(allow):
        print(f"DUPLICATE ROWS: {len(rows) - len(allow)}")
        bad += 1
    print(f"raw-type files tracked {len(trk)}, allowlisted {len(allow)}, problems {bad}"
          + (f" (mutate={mutate})" if mutate else ""))
    return 1 if bad else 0


def reason(r):
    c = r["class"]
    if c == "old":
        return f"added {r['date']}, before the raw-data repository ({RAW_START})"
    readers = [x for x in r["named_in_code"].split(";") if x]
    for k, why in STAY_WHY.items():
        if any(x.startswith(k) or x == k for x in readers):
            return why
    if c in ("cited", "unnamed"):
        return f"{c}: to move to the raw-data repository (I1318-moved/{r['path']})"
    return "named by " + ", ".join(readers)


def write_allow(inv_path, out=ALLOW):
    with open(inv_path, newline="", encoding="utf-8") as f:
        inv = {r["path"]: r for r in csv.DictReader(f)}
    here = [p for p in tracked() if is_raw_type(p)]
    miss = [p for p in here if p not in inv]
    if miss:
        raise SystemExit(f"not in the inventory: {miss[:5]}")
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["path", "class", "reader", "reason"])
        for p in sorted(here):
            r = inv[p]
            readers = ";".join(x for x in r["named_in_code"].split(";") if x) if r["class"] != "old" else ""
            w.writerow([p, r["class"], readers, reason(r)])
    print(f"wrote {out}: {len(here)} rows")


def sha_at(ref, paths):
    p = subprocess.Popen(["git", "cat-file", "--batch"], stdin=subprocess.PIPE, stdout=subprocess.PIPE)
    res = {}
    for q in paths:
        p.stdin.write(f"{ref}:{q}\n".encode())
        p.stdin.flush()
        hdr = p.stdout.readline().split()
        if len(hdr) != 3:
            raise SystemExit(f"{ref}:{q} not found")
        n = int(hdr[2])
        h = hashlib.sha256()
        left = n
        while left:
            b = p.stdout.read(min(left, 1 << 20))
            h.update(b)
            left -= len(b)
        p.stdout.read(1)
        res[q] = (n, h.hexdigest())
    p.stdin.close()
    p.wait()
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["check", "inventory", "moved", "allow"])
    ap.add_argument("--mutate", choices=["new", "gone"])
    ap.add_argument("--out")
    ap.add_argument("--inventory")
    ap.add_argument("--ref", default="origin/main")
    a = ap.parse_args()
    if a.cmd == "check":
        sys.exit(check(a.mutate))
    if a.cmd == "inventory":
        rows, weak = inventory()
        with open(a.out, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["path", "size", "class", "commit", "date", "named_in_code", "named_in_prose"])
            for r in rows:
                w.writerow([r["path"], r["size"], r["class_"], r["commit"], r["date"], r["code"], r["prose"]])
        with open(a.out.rsplit(".", 1)[0] + "_weak.csv", "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["referrer", "pattern", "kind"])
            w.writerows(sorted(set(weak)))
        n = defaultdict(int)
        for r in rows:
            n[r["class_"]] += 1
        print(dict(n), f"weak sites {len(set(weak))}")
        return
    if a.cmd == "allow":
        write_allow(a.inventory)
        return
    if a.cmd == "moved":
        with open(a.inventory, newline="", encoding="utf-8") as f:
            inv = list(csv.DictReader(f))
        here = set(tracked())
        gone = [r for r in inv if r["path"] not in here]
        sh = sha_at(a.ref, [r["path"] for r in gone])
        with open(a.out, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["path", "size", "sha256", "class", "adding_commit"])
            for r in gone:
                n, h = sh[r["path"]]
                w.writerow([r["path"], n, h, r["class"], r["commit"]])
        print(f"moved {len(gone)} files, {sum(int(r['size']) for r in gone)} bytes")


if __name__ == "__main__":
    main()
