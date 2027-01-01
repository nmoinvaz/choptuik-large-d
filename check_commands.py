#!/usr/bin/env python3
"""The check commands the repository names, and whether each still passes (#1326).

A check command is a tracked .py or .sh script with the argument check, --check, selftest or --selftest. It is collected
from code blocks and inline code of the tracked notes, from the module docstrings of the tracked .py files and from the
run blocks of .github/workflows. Forms without such an argument (check_x.py alone, --verify) are not collected.

    python3 check_commands.py collect                          write data/check_commands.csv, nothing is run
    python3 check_commands.py run --trees=A,B --logs=DIR       run what is not left out, then write the table
    python3 check_commands.py record --trees=A,B --logs=DIR    write DIR's results into the table's own list
    python3 check_commands.py selftest [--mutate=noinline|nocd|nodoc|swap|keeppath|noinput|cut|prose|redirect|noexpect|onepath]

A command that reads a raw-data folder is run when the text that names the command also names the folder and a commit; the
column `input` says which, and the clones have to be beside the worktree. Without a commit the command is left out.

The column `expect` holds the exit code of a command that exits non-zero by design (EXPECT below); it passes on that code.

`run` needs one throwaway worktree per simultaneous command (--trees), since a command may write files. Each command
runs under ulimit -t 300 and ulimit -v 2500000 at nice 19, pinned to one core. After it, changed tracked files are put
back and new files are moved to DIR/made/. --python names the interpreter (default: this one). --only=REGEX runs a
part. Results are kept in DIR/results.jsonl, so a stopped run resumes. `record` runs nothing and does not collect
again, so the table keeps the list that was run although the texts have changed since.

Two controls are in every run, one that must pass and one that must fail; `run` exits 1 if either is reported
otherwise. `selftest` runs the collector on planted texts and the runner on the two controls; each --mutate must
exit 1. Exit 0 from `run` means only that the run itself and its controls were right, not that every check passed."""
import argparse
import ast
import concurrent.futures
import csv
import json
import os
import queue
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
TABLE = "data/check_commands.csv"
COLUMNS = ["file", "also_named_in", "command", "cwd", "ci", "source", "as_written", "left_out",
           "status", "exit", "seconds", "writes", "last_line", "input", "expect"]
TOKEN = re.compile(r"^(check|selftest|--check(=.*)?|--selftest)$")
HINT = re.compile(r"(?<![\w./])(--check|--selftest|selftest|check)(?![\w-])")
SCRIPT = re.compile(r"^(\./)?[A-Za-z0-9_./-]*[A-Za-z0-9_]\.(py|sh)$")
INPUT = re.compile(r"STATE|RAW|DIR\b|FOLDER|SAMPLE|JSONL|NPZ|\.npz|\.jsonl|choptuik-large-d-raw|^I\d+-\w+/")
RAWARG = re.compile(r"^(?:--[\w-]+=)?((?:\.\./)+choptuik-large-d-(raw2?)/(I\d+-[\w.-]+)(?:/\S*)?)$")
KINK = "../../../../choptuik-large-d-raw2/I1326-kinkrate-dh370/gl/s6_4_G3_"
EXPECT = {  # (cwd, command) that exits non-zero by design: the code the note beside it states
    ("solver/newmath/polar_period", "python3 table.py check"): 1,  # notes/POLAR_PERIOD.md: solution 3 does not converge
    ("solver/newmath/kinkrate",  # notes/KINK_RATE.md: the held-out grids fail
     f"python3 grid_rates.py check --extra={KINK}e.csv --extra={KINK}a.csv --tol=0.05"): 1,
}
CONTROLS = [("control-pass", ["-c", "print('control passes')"], "pass"),
            ("control-fail", ["-c", "raise SystemExit('control fails')"], "fail")]
CPU_S, VMEM_KB, WALL_S = 300, 2500000, 1500


class Repo:
    def __init__(self, root, files=None):
        self.root = root
        if files is None:
            out = subprocess.run(["git", "-C", root, "ls-files", "-z"], capture_output=True, check=True).stdout
            files = [f for f in out.decode().split("\0") if f]
        self.files = set(files)
        self.names = {}
        for f in sorted(self.files):
            self.names.setdefault(os.path.basename(f), []).append(f)
        self._text = {}

    def text(self, f):
        if f not in self._text:
            try:
                with open(os.path.join(self.root, f), encoding="utf-8", errors="replace") as fh:
                    self._text[f] = fh.read()
            except OSError:
                self._text[f] = ""
        return self._text[f]

    def locate(self, tok, note, cd, context=""):
        """(tracked path, cwd, how) of a script token written in `note` after `cd`; (None, cd, '') if none."""
        tok = tok[2:] if tok.startswith("./") else tok
        folder = os.path.dirname(note)
        for base, how in ([(cd, "cd")] if cd else []) + [("", "root"), (folder, "note folder")]:
            p = os.path.normpath(os.path.join(base, tok))
            if p in self.files:
                return p, base or ".", how
        found = [f for f in self.names.get(os.path.basename(tok), []) if f == tok or f.endswith("/" + tok)]
        if not found:
            return None, cd or ".", ""
        whole = self.text(note)
        def rank(f):
            d = os.path.dirname(f)
            common = os.path.commonpath([d, folder]) if d and folder else ""
            return (d not in context if d else True, d not in whole if d else True, -len(common), len(f), f)
        best = sorted(found, key=rank)[0]
        base = best[:-len(tok)].rstrip("/") or "."
        if base != "." and re.search(r"(?<![\w/])" + re.escape(base) + r"(?![\w])", whole):
            return best, base, "folder named in the file"
        return best, base, "name" if len(found) == 1 else f"name, 1 of {len(found)}"

    def has_mode(self, path, token):
        s = self.text(path)
        word = token.split("=")[0]
        if word.startswith("--"):
            return re.search(r"[\"']" + re.escape(word) + r"[\"'=]", s) is not None or f'"{word}" in' in s
        return re.search(r"[\"']" + word + r"[\"']|def (cmd_|mode_|run_)?" + word + r"\b", s) is not None


def stated_minutes(comment):
    best = 0.0
    for m in re.finditer(r"(\d+(?:\.\d+)?)(?:\s*[–-]\s*(\d+(?:\.\d+)?))?\s*(min\b|minutes?|hours?|h\b|days?)", comment):
        v = float(m.group(2) or m.group(1))
        v *= 1 if m.group(3).startswith("m") else 60 if m.group(3).startswith("h") else 1440
        best = max(best, v)
    if re.search(r"\b(overnight|core-hours|slow)\b", comment):
        best = max(best, 60)
    return best


def unbracket(s):
    """Drop optional [..] parts, but open those that hold a check token."""
    while True:
        m = re.search(r"\[([^\[\]]*)\]", s)
        if not m:
            return s
        s = s[:m.start()] + (" " + m.group(1) + " " if HINT.search(m.group(1)) else " ") + s[m.end():]


def split_segments(line):
    return [p for p in re.split(r"\s*(?:&&|\|\||;|\s\|\s(?![\w-]+(?:\s\|\s|\s*$)))\s*", line) if p]


def words(s):
    try:
        lex = shlex.shlex(s, posix=True)
        lex.whitespace_split = True
        lex.commenters = ""
        return list(lex)
    except ValueError:
        return s.split()


def expand(args):
    """Alternatives (check|selftest, {a,b}, check / solve, --mutate=a|b) become one argument list each."""
    joined = " ".join(args)
    if re.fullmatch(r"[\w-]+(?: [/|] [\w-]+)+(?: .*)?", joined):
        alts = re.match(r"[\w-]+(?: [/|] [\w-]+)+", joined).group(0)
        return [[a] for a in re.split(r" [/|] ", alts) if TOKEN.match(a)]
    lists = [[]]
    for a in args:
        choices = [a]
        m = re.fullmatch(r"\{([^}]*,[^}]*)\}", a)
        if m:
            choices = m.group(1).split(",")
        elif re.fullmatch(r"(--\w[\w-]*=)?[\w:.-]+(\|[\w:.-]+)+", a):
            head = re.match(r"(--\w[\w-]*=)?", a).group(0)
            choices = [head + c for c in a[len(head):].split("|")]
        if len(choices) > 1 and not a.startswith("--mutate"):
            hit = [c for c in choices if TOKEN.match(c)]
            choices = hit or choices[:1]
        lists = [x + [c] for x in lists for c in choices]
    return lists


def is_placeholder(a):
    if a in ("...", "…") or "<" in a or "…" in a or "$" in a or "{" in a or "..." in a:
        return True
    if a.endswith("=") or re.fullmatch(r"(--\w[\w-]*=)?\w+:[A-Z]{1,3}", a):
        return True
    v = a.split("=", 1)[1] if a.startswith("--") and "=" in a else a
    if v.startswith("-"):
        return False
    return re.fullmatch(r"[A-Z][A-Z0-9_]*(\.\w+)?(:[A-Z]+)?", v) is not None or re.match(r"(RAW|SCRATCH|DIR)/", v) is not None


def commands(line, strict, mutate=""):
    """(env, interpreter flags, script, args, comment, cd) for each command in one line of code or usage text.
    strict=False: the line is prose, so the arguments stop where they no longer look like arguments."""
    out, cd = [], None
    line = line.replace("\\|", "|").replace("`", " ").strip()
    line = re.sub(r"^[$>]\s+", "", line)
    comment = ""
    m = re.search(r"(^|\s)#\s?(.*)$", line)
    if m:
        line, comment = line[:m.start()], m.group(2)
    if not strict:
        if mutate != "cut":
            line = re.sub(r"(?<![\w-])(check|selftest)\s{2,}(?=--\w)", r"\1 ", line)  # "check  --orbit F" is one command
        parts = re.split(r"(?<=\S)\s{2,}", line, maxsplit=1)
        if len(parts) > 1 and re.search(r"\.(py|sh)\b", parts[0]):
            line, comment = parts[0], parts[1] + " " + comment
    for seg in split_segments(line):
        w = words(unbracket(seg))
        if not w:
            continue
        if w[0] == "cd" and len(w) > 1:
            cd = w[1]
            continue
        k = next((i for i, t in enumerate(w) if SCRIPT.match(t)), None)
        if k is None:
            continue
        env = [t for t in w[:k] if re.match(r"[A-Z_][A-Z0-9_]*=", t)]
        flags = [t for t in w[:k] if t in ("-B", "-I", "-O")]
        args = []
        for j, t in enumerate(w[k + 1:], k + 1):
            placeholder = mutate != "redirect" and t.startswith("<") and t != "<" and any(">" in x for x in w[j:])
            if (t.startswith((">", "2>", "<")) and not placeholder) or t in ("&", "|", "->", "→", "=>") or (
                    t == "exit" and j + 1 < len(w) and w[j + 1][:1].isdigit()):
                break
            if not strict:
                prev = args[-1] if args else ""
                t = t.rstrip(".,;:)")
                if not t or t.startswith("("):
                    if args and args[-1].startswith("--") and "=" not in args[-1] and not TOKEN.match(args[-1]):
                        args.pop()
                    break
                looks = (re.match(r"--?[A-Za-z]", t) or TOKEN.match(t) or re.fullmatch(r"[\d.:,+-]+|[A-Z][A-Z0-9_.]*", t)
                         or "/" in t or "|" in t or re.search(r"\.\w{2,5}$", t)
                         or (prev.startswith("--") and "=" not in prev and not TOKEN.match(prev)))
                if not looks:
                    break
            args.append(t)
        out.append((env, flags, w[k], args, comment, cd))
    return out


class Collector:
    def __init__(self, repo, mutate=""):
        self.repo, self.mutate = repo, mutate
        self.found = []

    def add(self, note, source, line, strict, cd="", context="", need_mode=False):
        for env, flags, tok, args, comment, own_cd in commands(line, strict, self.mutate):
            where = own_cd if own_cd is not None else cd
            if self.mutate == "nocd":
                where = ""
            for alt in expand(args):
                if not any(TOKEN.match(a) for a in alt):
                    continue
                path, cwd, how = self.repo.locate(tok, note, where, context)
                token = next(a for a in alt if TOKEN.match(a))
                if need_mode and (path is None or not self.repo.has_mode(path, token)):
                    continue
                self.found.append(dict(file=note, source=source, script=path, tok=tok, args=alt, env=env, flags=flags,
                                       cwd=cwd, how=how, comment=comment))

    def note(self, f):
        lines = self.repo.text(f).split("\n")
        fence, cd, context, recent = False, "", "", None
        joined = ""
        for line in lines:
            if re.match(r"\s*(```|~~~)", line):
                fence, cd, joined = not fence, "", ""
                continue
            if fence:
                if line.rstrip().endswith("\\"):
                    joined += line.rstrip()[:-1] + " "
                    continue
                line, joined = joined + line, ""
                s = re.sub(r"^\s*[$>]\s+", "", line.strip())
                m = re.match(r"cd\s+([\w./-]+)\s*(#.*)?$", s)
                if m:
                    cd = os.path.normpath(os.path.join(cd, m.group(1))) if m.group(1).startswith("..") else m.group(1)
                    continue
                run = re.match(r"(cd\s|nice\s|uv\s|bash\s|python3?\s|\./|[A-Z_][A-Z0-9_]*=|for\s)", s)
                self.add(f, "code block", s, bool(run), cd, context)
                continue
            if not line.strip() or line.startswith("#"):
                recent = None
                context = ""
            context += " " + line
            if self.mutate == "noinline":
                continue
            for m in re.finditer(r"`([^`]+)`", line):
                span = m.group(1).strip()
                named = re.findall(r"[A-Za-z0-9_./-]*[A-Za-z0-9_]\.(?:py|sh)\b", span)
                if named:
                    recent = named[-1]
                    self.add(f, "inline code", span, True, "", context)
                    continue
                first = span.split()[0] if span.split() else ""
                if TOKEN.match(first) and recent:
                    before = re.findall(r"[A-Za-z0-9_./-]*[A-Za-z0-9_]\.py\b", line[:m.start()])
                    self.add(f, "inline code, script from the text", f"{before[-1] if before else recent} {span}",
                             False, "", context, need_mode=True)
            plain = re.findall(r"[A-Za-z0-9_./-]*[A-Za-z0-9_]\.py\b", re.sub(r"`[^`]*`", " ", line))
            if plain:
                recent = plain[-1]

    def docstring(self, f):
        if self.mutate == "nodoc":
            return
        try:
            doc = ast.get_docstring(ast.parse(self.repo.text(f))) or ""
        except (SyntaxError, ValueError):
            return
        own = os.path.basename(f)
        first, prose = len(self.found), []
        for line in doc.split("\n"):
            if not HINT.search(line):
                continue
            s = line.strip().replace("`", " ")
            if re.search(r"[A-Za-z0-9_]\.(py|sh)\b", s):
                start = re.search(r"((?:[A-Z_]+=\S+\s+)*(?:nice -n \d+\s+)?(?:python3?\s+(?:-[BIO]\s+)*)?"
                                  r"[A-Za-z0-9_./-]*[A-Za-z0-9_]\.(?:py|sh)\b.*)$", s)
                before = len(self.found)
                if start:
                    self.add(f, "docstring", start.group(1), False, "", doc)
                if len(self.found) > before:
                    continue
            m = re.match(r"(?:(?:modes?|usage)\s*:\s*)?(check|selftest)(\s{2,}|\s*$|\s+\[|\s+--)", s, re.I)
            if m and self.repo.has_mode(f, m.group(1)):
                self.add(f, "docstring", f"{own} {m.group(1)}", True, "", doc)
                continue
            for flag in re.findall(r"(?<![\w-])(--check|--selftest)(?![\w=-])", s):
                if self.repo.has_mode(f, flag) and not re.search(r"\.py\b", s):
                    before = len(self.found)
                    self.add(f, "docstring", f"{own} {flag}", True, "", doc)
                    prose += self.found[before:]
        if self.mutate == "prose":
            return
        # a flag named in a sentence is no command where the docstring writes it with a value, as in "--selftest ORBIT.npz"
        valued = {a for c in self.found[first:] if c["script"] == f for a, b in zip(c["args"], c["args"][1:]) if b[:1] not in "-["}
        for c in prose:
            if c["args"][-1] in valued:
                self.found.remove(c)

    def workflow(self, f):
        lines = self.repo.text(f).split("\n")
        workdir, run_indent, cd, loop = "", None, "", {}
        for line in lines:
            ind = len(line) - len(line.lstrip())
            s = line.strip()
            if run_indent is not None and s and ind <= run_indent:
                run_indent = None
            if run_indent is None:
                if s.startswith("- "):
                    workdir, cd = "", ""
                m = re.match(r"working-directory:\s*(\S+)", s)
                if m:
                    workdir = m.group(1)
                m = re.match(r"(?:- )?run:\s*(.*)$", s)
                if m:
                    cd, loop = workdir, {}
                    if m.group(1) in ("|", ">", "|-", ">-"):
                        run_indent = ind
                    else:
                        self.add(f, "workflow", m.group(1), True, cd)
                continue
            m = re.match(r"cd\s+([\w./-]+)$", s)
            if m:
                cd = m.group(1)
                continue
            m = re.match(r"for (\w+) in ([^;]+); do", s)
            if m:
                loop[m.group(1)] = True
            s = re.sub(r"^(for \w+ in [^;]+; do\s*|if\s+|then\s+|set \+e;\s*|rc=0;\s*|timeout \S+\s+)+", "", s)
            s = re.sub(r"\$\{(\w+)[^}]*\}|\$(\w+)", "*", s)
            self.add(f, "workflow", s, True, cd)

    def collect(self):
        for f in sorted(self.repo.files):
            if f.startswith(".github/workflows/"):
                self.workflow(f)
            elif f.endswith(".md") and not re.fullmatch(r"REPORT_\w+\.md", f):
                self.note(f)
            elif f.endswith(".py") and f != "check_commands.py":
                self.docstring(f)
        return self.found


def top_imports(repo, path, seen):
    """Modules imported at the top level of a script and of the local modules it imports there."""
    if path in seen:
        return set()
    seen.add(path)
    try:
        tree = ast.parse(repo.text(path))
    except (SyntaxError, ValueError):
        return set()
    out, stack = set(), list(tree.body)
    while stack:
        n = stack.pop()
        if isinstance(n, ast.Import):
            names = [a.name for a in n.names]
        elif isinstance(n, ast.ImportFrom):
            names = [n.module or ""]
        else:
            if isinstance(n, (ast.With, ast.For, ast.While)):
                stack += n.body
            continue
        for name in names:
            head = name.split(".")[0]
            out.add(head)
            local = os.path.normpath(os.path.join(os.path.dirname(path), head + ".py"))
            for cand in (local, "hp/" + head + ".py"):
                if cand in repo.files:
                    out |= top_imports(repo, cand, seen)
                    break
    return out


def paths_in(arg, mutate=""):
    """The paths of an argument whose value may join several with ':' or ','."""
    return [arg] if mutate == "onepath" else re.split(r"[:,]", arg)


def raw_input(repo, args, files, mutate=""):
    """(the raw folders the arguments read, each with the commit a naming file states; whether every input is so named)."""
    named, all_named = set(), True
    for a in [p for arg in args for p in paths_in(arg, mutate)]:
        m = RAWARG.match(a)
        if not m:
            if INPUT.search(a) and (not TOKEN.match(a) or "=" in a):
                all_named = False
            continue
        for f in files:
            hit = re.search(re.escape(m[3]) + r"(?![\w/.-])`?.{0,60}?\bcommit `?([0-9a-f]{8,40})", " ".join(repo.text(f).split()))
            if hit:
                named.add(f"choptuik-large-d-{m[2]} {m[3]} at {hit[1]}")
                break
        else:
            all_named = False
    return "; ".join(sorted(named)), bool(named) and all_named


def missing_input(command, cwd, mutate=""):
    """The first raw path of the command that is not there."""
    for a in [p for arg in shlex.split(command) for p in paths_in(arg, mutate)]:
        m = RAWARG.match(a)
        if m and not os.path.exists(os.path.join(cwd, m[1])):
            return m[1]
    return ""


def left_out(repo, c):
    """Why a command is not run, or ''."""
    args = c["args"]
    if c["source"] == "workflow" and any("*" in a for a in args):
        return "workflow loop, its values are not expanded"
    if not c.get("input_named") and any(INPUT.search(a) for a in args if not TOKEN.match(a) or "=" in a):
        return "raw data or an input file"
    if any(is_placeholder(a) for a in args):
        return "an argument the text does not give"
    if c["script"] is None:
        return "script not in the repository"
    if "--lean" in args:
        return "build"
    imports = top_imports(repo, c["script"], set()) if c["script"].endswith(".py") else set()
    if "hpkernel" in imports:
        return "build"
    if imports & {"cupy", "mlx", "torch", "pyopencl", "Metal"}:
        return "GPU"
    if imports & {"requests", "urllib"} and re.search(r"urlopen|requests\.get", repo.text(c["script"])):
        return "network"
    if stated_minutes(c["comment"]) >= 5:
        return "long by its text"
    return ""


def table_rows(repo, found, mutate=""):
    """One row per (script, arguments), named by the note that states it most exactly."""
    order = {"code block": 0, "inline code": 1, "docstring": 2, "inline code, script from the text": 3, "workflow": 4}
    ci_exact, ci_mode = set(), set()
    for c in found:
        if c["source"] == "workflow":
            ci_exact.add((c["script"], tuple(c["args"])))
            ci_mode.add((c["script"], next(a for a in c["args"] if TOKEN.match(a))))
    groups = {}
    for c in found:
        key = (c["script"] or c["tok"], tuple(c["args"]), tuple(c["env"]))
        groups.setdefault(key, []).append(c)
    rows = []
    for key, cs in sorted(groups.items(), key=lambda kv: (str(kv[0][0]), kv[0][1])):
        cs.sort(key=lambda c: (order[c["source"]], not c["how"] in ("cd", "root", "note folder"), c["file"]))
        c = cs[0]
        script = c["script"]
        tok = os.path.relpath(script, c["cwd"]) if script else c["tok"]
        token = next(a for a in c["args"] if TOKEN.match(a))
        ci = ("yes" if (script, tuple(c["args"])) in ci_exact else "other arguments"
              if (script, token) in ci_mode else "no")
        unfound = sorted({x["file"] for x in cs if x["source"] == "code block" and x["how"].startswith("name")})
        as_written = "path not found from the stated folder in " + " ".join(unfound) if unfound else ""
        source, c["input_named"] = ("", False) if mutate == "noinput" else raw_input(repo, c["args"], [x["file"] for x in cs], mutate)
        reason = left_out(repo, c)
        if not reason:
            long = max(stated_minutes(x["comment"]) for x in cs)
            reason = "long by its text" if long >= 5 else ""
        names = sorted({x["file"] for x in cs} - {c["file"]})
        run = c["env"] + ["python3" if tok.endswith(".py") else "bash"] + c["flags"] + [tok] + c["args"]
        rows.append(dict(file=c["file"], also_named_in=" ".join(names), command=shlex.join(run), cwd=c["cwd"], ci=ci,
                         source=c["source"], as_written=as_written, left_out=reason, status="", exit="", seconds="",
                         writes="", last_line="", input=source, expect=str(EXPECT.get((c["cwd"], shlex.join(run)), ""))))
    return rows


def classify(command, rc, out, expect=""):
    """Status of one finished command. A --mutate argument marks a control, which must exit non-zero; `expect` is the
    exit code of a command that is not meant to exit 0, which then passes on that code and no traceback."""
    if rc in (124, 137, -9, -24, 152) or "CPU time limit exceeded" in out:
        return "not run here: time limit"
    if rc != 0:
        if re.search(r"^MemoryError|Cannot allocate memory|Unable to allocate", out, re.M):
            return "not run here: memory limit"
        m = re.search(r"ModuleNotFoundError: No module named '([\w.]+)'", out)
        if m:
            return f"missing package: {m.group(1)}"
        if re.search(r"needs multidouble [\d.]+", out):
            return "missing package: multidouble"
        if re.search(r"^usage:.*\n(.*\n)*?.*error: |unrecognized arguments|invalid choice:|can't open file", out, re.M):
            return "cannot run as written"
    if expect != "":
        return "pass" if rc == int(expect) and "Traceback (most recent call last)" not in out else "fail"
    if "--mutate" in command:
        return "control fired" if rc != 0 else "control silent"
    return "pass" if rc == 0 else "fail"


def porcelain(tree):
    out = subprocess.run(["git", "-C", tree, "status", "--porcelain", "-z", "--untracked-files=all", "--ignored"],
                         capture_output=True, check=True).stdout.decode()
    return [(e[:2], e[3:]) for e in out.split("\0") if e]


def restore(tree, made):
    """Put the throwaway worktree back and keep what the command wrote under `made`."""
    changes = porcelain(tree)
    shown = []
    for code, path in changes:
        src = os.path.join(tree, path)
        if code in ("??", "!!"):
            if os.path.exists(src):
                dst = os.path.join(made, path)
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                shutil.move(src, dst)
            shown.append("new " + path)
        else:
            if os.path.exists(src):
                dst = os.path.join(made, path)
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                shutil.copy2(src, dst)
            subprocess.run(["git", "-C", tree, "checkout", "-q", "HEAD", "--", path], check=True)
            shown.append("changed " + path)
    return "; ".join(shown)


def execute(argv, env_extra, cwd, core, log):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               PYTHONDONTWRITEBYTECODE="1", PYTHONUNBUFFERED="1", MPLBACKEND="Agg", **env_extra)
    pin = ["taskset", "-c", str(core)] if shutil.which("taskset") else []
    limit = f"ulimit -t {CPU_S}; ulimit -v {VMEM_KB}; " if sys.platform == "linux" else f"ulimit -t {CPU_S}; "
    full = pin + ["bash", "-c", limit + 'exec nice -n 19 "$@"', "run"] + argv
    start = time.monotonic()
    with open(log, "wb") as fh:
        p = subprocess.Popen(full, cwd=cwd, env=env, stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                             start_new_session=True)
        try:
            rc = p.wait(timeout=WALL_S)
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, 9)
            p.wait()
            rc = 124
    with open(log, encoding="utf-8", errors="replace") as fh:
        out = fh.read()
    return rc, time.monotonic() - start, out


def last_line(out):
    lines = [x.strip() for x in out.split("\n") if x.strip()]
    return re.sub(r"\s+", " ", lines[-1])[:200] if lines else ""


def tidy(line, trees, mutate=""):
    """The line without this machine's folders."""
    if mutate == "keeppath":
        return line
    for t in trees:
        line = line.replace(t + os.sep, "")
    return line.replace(os.path.expanduser("~") + os.sep, "~/")


def do_record(table, opt):
    trees = [os.path.abspath(t) for t in opt.trees.split(",")]
    with open(table, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    with open(os.path.join(opt.logs, "results.jsonl"), encoding="utf-8") as fh:
        done = {(d["command"], d["cwd"]): d for d in map(json.loads, fh)}
    lost = []
    for r in rows:
        if r["left_out"]:
            continue
        d = done.get((r["command"], r["cwd"]))
        if not d:
            lost.append(f"{r['cwd']}: {r['command']}")
            continue
        r.update({k: d[k] for k in ("status", "exit", "seconds", "writes", "last_line")})
        r["last_line"] = tidy(r["last_line"], trees)
    return rows, lost


def argv_of(row, python):
    w = shlex.split(row["command"])
    env = {}
    while w and re.match(r"[A-Z_][A-Z0-9_]*=", w[0]):
        k, v = w.pop(0).split("=", 1)
        env[k] = v
    w[0] = python if w[0] == "python3" else w[0]
    return env, w


def run_controls(python, cwd, logs, mutate=""):
    bad = []
    for name, args, want in CONTROLS:
        rc, _, out = execute([python] + args, {}, cwd, 0, os.path.join(logs, name + ".log"))
        if mutate == "swap":
            rc = 1 if rc == 0 else 0
        got = classify(name, rc, out)
        print(f"{name}: exit {rc}, reported {got}, expected {want}")
        if got != want:
            bad.append(name)
    return bad


def write_table(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def summary(rows):
    count = {}
    for r in rows:
        key = "left out: " + r["left_out"] if r["left_out"] else r["status"] or "to run"
        count[key] = count.get(key, 0) + 1
    print(f"{len(rows)} commands, {sum(bool(r['left_out']) for r in rows)} left out, "
          f"{sum(r['ci'] == 'yes' for r in rows)} run by CI with the same arguments")
    for k in sorted(count):
        print(f"  {count[k]:5d}  {k}")


def do_run(rows, opt):
    trees = [os.path.abspath(t) for t in opt.trees.split(",")]
    logs = os.path.abspath(opt.logs)
    os.makedirs(os.path.join(logs, "made"), exist_ok=True)
    for t in trees:
        if t == ROOT or porcelain(t):
            sys.exit(f"{t}: not a clean throwaway worktree")
    bad = run_controls(opt.python, trees[0], logs)
    store = os.path.join(logs, "results.jsonl")
    done = {}
    if os.path.exists(store):
        with open(store, encoding="utf-8") as fh:
            for line in fh:
                d = json.loads(line)
                done[(d["command"], d["cwd"])] = d
    todo = [(i, r) for i, r in enumerate(rows)
            if not r["left_out"] and (r["command"], r["cwd"]) not in done
            and (not opt.only or re.search(opt.only, r["command"] + " @" + r["cwd"]))]
    slots = queue.Queue()
    for k, t in enumerate(trees):
        slots.put((k, t))

    def one(item):
        i, r = item
        k, tree = slots.get()
        try:
            env, argv = argv_of(r, opt.python)
            cwd = os.path.join(tree, r["cwd"])
            tag = f"{i:04d}"
            if not os.path.isdir(cwd):
                return r, dict(status="cannot run as written", exit="", seconds="", writes="", last_line="no such folder")
            gone = r["input"] and missing_input(r["command"], cwd)
            if gone:
                return r, dict(status="not run here: raw input missing", exit="", seconds="", writes="", last_line=gone)
            rc, sec, out = execute(argv, env, cwd, opt.first_core + k, os.path.join(logs, tag + ".log"))
            writes = restore(tree, os.path.join(logs, "made", tag))
            return r, dict(status=classify(r["command"], rc, out, r["expect"]), exit=rc, seconds=round(sec, 1), writes=writes,
                           last_line=last_line(out), log=tag + ".log")
        finally:
            slots.put((k, tree))

    with open(store, "a", encoding="utf-8") as fh, concurrent.futures.ThreadPoolExecutor(len(trees)) as pool:
        for n, future in enumerate(concurrent.futures.as_completed([pool.submit(one, t) for t in todo]), 1):
            r, res = future.result()
            d = dict(res, command=r["command"], cwd=r["cwd"])
            done[(r["command"], r["cwd"])] = d
            fh.write(json.dumps(d) + "\n")
            fh.flush()
            print(f"{n}/{len(todo)} {d['status']:28s} {d['exit']!s:4s} {d['seconds']!s:7s} {r['cwd']}: {r['command']}",
                  flush=True)
    for r in rows:
        d = done.get((r["command"], r["cwd"]))
        if d and not r["left_out"]:
            r.update({k: d[k] for k in ("status", "exit", "seconds", "writes", "last_line")})
    return bad


PLANTED = {
    "notes/A.md": "Run `solver/tool.py check`; its `selftest` also plants a root.\n\n```sh\ncd solver\npython3 tool.py selftest --mutate=a|b  # 2 s\n"
                  "python3 tool.py check --deep   # 3 hours\n```\n\n```sh\ncd other\npython3 tool.py selftest --mutate=c\n```\n",
    "solver/tool.py": '"""Tool.\n\n    python3 tool.py check [--fast]     exit 1 on any failure\n"""\n'
                      "MODES = ['check', 'selftest']\n",
    "other/tool.py": "MODES = []\n",
    "notes/R.md": "Folder `I1-x-m` of choptuik-large-d-raw2, commit 0123abcd.\n\n`solver/read.py check ../choptuik-large-d-raw2/I1-x-m/a.npz`\n\n"
                  "`solver/read.py check ../choptuik-large-d-raw2/I2-y-m/a.npz`, whose commit nothing names.\n\n"
                  "`solver/read.py check --parts=../choptuik-large-d-raw2/I1-x-m/b.gz:../choptuik-large-d-raw2/I1-x-m/c:3`\n",
    "solver/read.py": "MODES = ['check']\n",
    "solver/two.py": '''"""T.\n\n    two.py check  --fast    quick\n    two.py [--check]     --check draws\n"""\nMODES = ['check']\nFLAGS = ['--check']\n''',
    "solver/both.py": '''"""B.\n\n    python3 both.py --selftest STATE.npz    controls\n\nFor --selftest a link is dropped.\n"""\nFLAGS = ['--selftest']\n''',
    "solver/more.py": '''"""M.\n\n    python3 more.py --selftest --deep    controls\n\nFor --selftest a link is dropped.\n"""\nFLAGS = ['--selftest']\n''',
    "notes/P.md": "`solver/tool.py check <the folder>` compares.\n",
    "solver/fig.py": '"""Draws a picture.\n\nWith --check it compares the file with the table.\n"""\n'
                     "FLAGS = ['--check']\n",
    ".github/workflows/w.yml": "jobs:\n  a:\n    steps:\n      - name: x\n        working-directory: solver\n"
                               "        run: |\n          python tool.py check\n",
}
EXPECTED = {("python3 solver/tool.py check", "."), ("python3 tool.py selftest --mutate=a", "solver"),
            ("python3 tool.py selftest --mutate=b", "solver"), ("python3 tool.py check --deep", "solver"),
            ("python3 solver/tool.py selftest", "."), ("python3 fig.py --check", "solver"),
            ("python3 tool.py selftest --mutate=c", "other"),
            ("python3 two.py check --fast", "solver"), ("python3 two.py --check", "solver"), ("python3 both.py --selftest STATE.npz", "solver"),
            ("python3 more.py --selftest --deep", "solver"), ("python3 more.py --selftest", "solver"),
            ("python3 solver/tool.py check '<the' 'folder>'", "."),
            ("python3 solver/read.py check ../choptuik-large-d-raw2/I1-x-m/a.npz", "."),
            ("python3 solver/read.py check ../choptuik-large-d-raw2/I2-y-m/a.npz", "."),
            ("python3 solver/read.py check --parts=../choptuik-large-d-raw2/I1-x-m/b.gz:../choptuik-large-d-raw2/I1-x-m/c:3", ".")}


def selftest(python, mutate):
    bad = []
    with tempfile.TemporaryDirectory() as d:
        for f, s in PLANTED.items():
            os.makedirs(os.path.dirname(os.path.join(d, f)), exist_ok=True)
            with open(os.path.join(d, f), "w", encoding="utf-8") as fh:
                fh.write(s)
        repo = Repo(d, list(PLANTED))
        rows = table_rows(repo, Collector(repo, mutate).collect(), mutate)
        got = {(r["command"], r["cwd"]) for r in rows}
        for x in sorted(EXPECTED - got):
            bad.append(f"not collected: {x}")
        for x in sorted(got - EXPECTED):
            bad.append(f"collected though not planted: {x}")
        by = {r["command"]: r for r in rows}
        r = by.get("python3 tool.py check --deep")
        if r and r["left_out"] != "long by its text":
            bad.append("the 3 hour command was not left out")
        r = by.get("python3 solver/read.py check ../choptuik-large-d-raw2/I1-x-m/a.npz")
        if r and (r["left_out"] or r["input"] != "choptuik-large-d-raw2 I1-x-m at 0123abcd"):
            bad.append("a raw input with its folder and commit named was left out or not recorded")
        r = by.get("python3 solver/read.py check ../choptuik-large-d-raw2/I2-y-m/a.npz")
        if r and r["left_out"] != "raw data or an input file":
            bad.append("a raw input with no commit named was not left out")
        if missing_input("python3 x.py check ../choptuik-large-d-raw2/I1-x-m/a.npz", d) != "../choptuik-large-d-raw2/I1-x-m/a.npz":
            bad.append("an absent raw input was not seen")
        joined = "--parts=../choptuik-large-d-raw2/I1-x-m/b.gz:../choptuik-large-d-raw2/I1-x-m/c:3"
        r = by.get(f"python3 solver/read.py check {joined}")
        if r and (r["left_out"] or r["input"] != "choptuik-large-d-raw2 I1-x-m at 0123abcd"):
            bad.append("two raw paths in one argument were left out or not recorded")
        here = os.path.join(d, "run", "cwd")
        os.makedirs(here)
        os.makedirs(os.path.join(d, "run", "choptuik-large-d-raw2", "I1-x-m", "c"))
        open(os.path.join(d, "run", "choptuik-large-d-raw2", "I1-x-m", "b.gz"), "w").close()
        if missing_input(f"python3 x.py check {joined}", here, mutate):
            bad.append("two present raw paths in one argument were reported missing")
        if missing_input(f"python3 x.py check {joined.replace('/c:3', '/e:3')}", here, mutate) != "../choptuik-large-d-raw2/I1-x-m/e":
            bad.append("an absent second path of one argument was not seen")
        r = by.get("python3 solver/tool.py check")
        if r and r["ci"] != "yes":
            bad.append("the workflow's command was not marked as run by CI")
        bad += [f"runner control {x}" for x in run_controls(python, d, d, mutate)]
        for cmd, rc, out, want in [("x.py check", 1, "ModuleNotFoundError: No module named 'sympy'", "missing package: sympy"),
                                   ("x.py check --mutate=a", 1, "ModuleNotFoundError: No module named 'sympy'", "missing package: sympy"),
                                   ("x.py check --mutate=a", 0, "", "control silent"),
                                   ("x.py check", 2, "usage: x.py [-h]\nx.py: error: bad", "cannot run as written"),
                                   ("x.py check", 137, "", "not run here: time limit")]:
            if classify(cmd, rc, out) != want:
                bad.append(f"classify({cmd!r}, {rc}) is not {want!r}")
        for rc, out, want in [(1, "FAILED", "pass"), (0, "", "fail"), (2, "FAILED", "fail"),
                              (1, "Traceback (most recent call last):\nKeyError: 'x'", "fail")]:
            if classify("x.py check", rc, out, "" if mutate == "noexpect" else "1") != want:
                bad.append(f"exit {rc} where 1 is expected is not {want!r}")
    if tidy("/t/tree/a.py failed", ["/t/tree"], mutate) != "a.py failed":
        bad.append("a tree's folder stayed in the last line")
    for b in bad:
        print("FAIL", b)
    print(f"selftest: {len(bad)} failures" + (f" (mutate={mutate})" if mutate else ""))
    return 1 if bad else 0


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("mode", choices=["collect", "run", "record", "selftest"])
    p.add_argument("--trees", default="")
    p.add_argument("--logs", default="")
    p.add_argument("--only", default="")
    p.add_argument("--python", default=sys.executable)
    p.add_argument("--first-core", type=int, default=max(0, (os.cpu_count() or 2) - 2))
    p.add_argument("--out", default=os.path.join(ROOT, TABLE))
    p.add_argument("--mutate", default="", choices=["", "noinline", "nocd", "nodoc", "swap", "keeppath", "noinput", "cut", "prose", "redirect", "noexpect", "onepath"])
    opt = p.parse_args()
    if opt.mode == "selftest":
        return selftest(opt.python, opt.mutate)
    if opt.mutate:
        p.error("--mutate belongs to selftest")
    if opt.mode == "record":
        if not opt.trees or not opt.logs:
            p.error("record needs --trees and --logs")
        rows, lost = do_record(opt.out, opt)
        write_table(opt.out, rows)
        summary(rows)
        for x in lost:
            print("no result:", x)
        return 1 if lost else 0
    repo = Repo(ROOT)
    rows = table_rows(repo, Collector(repo).collect())
    bad = []
    if opt.mode == "run":
        if not opt.trees or not opt.logs:
            p.error("run needs --trees and --logs")
        os.environ["PATH"] = os.path.dirname(os.path.abspath(opt.python)) + os.pathsep + os.environ.get("PATH", "")
        bad = do_run(rows, opt)
    write_table(opt.out, rows)
    summary(rows)
    print(f"table: {opt.out}")
    if bad:
        print("controls reported wrongly:", " ".join(bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
