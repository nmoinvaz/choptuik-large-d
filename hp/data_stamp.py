#!/usr/bin/env python3
"""Commit stamp for a graph's footer: the last commit that changed the data the graph draws.

    from data_stamp import data_stamp
    f"hp/data/delta_dd.csv at choptuik-large-d {data_stamp('data/delta_dd.csv')}"

The stamp is the abbreviated hash of the last commit that touched the named paths (git log -1 -- paths), so a redraw
on a checkout where those paths have not changed prints the same text whatever HEAD is. It is always `abbrev`
characters (git's own abbreviation grows with the clone's size, so two clones would print different lengths; 9 for
this repository, 7 where a figure names the raw-data repository), and it ends in `+` when the paths have uncommitted
changes. Paths are relative to `repo` (default: this directory) or absolute; a raw pathspec such as
":(exclude)README.md" also works. Without a commit that touched them the stamp is "uncommitted"; outside a git
checkout, or in a shallow clone whose history ends at the last commit found, it is "unknown", since that commit may
not be the one that changed them. Standard library only.

    python3 data_stamp.py selftest [--mutate=head|nodirty|noabbrev]    exit 1 on any failure
    python3 data_stamp.py PATH...                                       print the stamp
"""
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ABBREV = 9
MUTATE = None  # selftest controls: head, nodirty, noabbrev


def _git(repo, *args):
    try:
        r = subprocess.run(["git", "--no-optional-locks", "-C", repo, *args], capture_output=True, text=True)
    except OSError:
        return None
    return r.stdout.strip() if r.returncode == 0 else None


def data_stamp(*paths, repo=HERE, abbrev=ABBREV):
    """the last commit that changed paths of repo, abbreviated to abbrev characters, then `+` if they are dirty"""
    if not paths:
        raise ValueError("data_stamp needs at least one path")
    spec = [] if MUTATE == "head" else ["--", *paths]
    abbrev_arg = [] if MUTATE == "noabbrev" else [f"--abbrev={abbrev}"]
    last = _git(repo, "log", "-1", "--format=%H %h", *abbrev_arg, *spec)
    if last is None:
        return "unknown"
    if not last:
        return "uncommitted"
    full, short = last.split()
    if _git(repo, "rev-parse", "--is-shallow-repository") == "true":
        shallow = _git(repo, "rev-parse", "--git-path", "shallow")
        try:
            with open(shallow if os.path.isabs(shallow) else os.path.join(repo, shallow)) as f:
                if full in f.read().split():
                    return "unknown"
        except OSError:
            return "unknown"
    dirty = MUTATE != "nodirty" and _git(repo, "status", "--porcelain", "--", *paths)
    return short + ("+" if dirty else "")


STAMP_TEXT = re.compile(r"[0-9a-f]{7,40}\+?|uncommitted|unknown")


def keep_old_stamp(path, svg, stamp):
    """svg, or the committed copy of the figure at path when the two differ only in the text of `stamp`

    A table commit that changes no plotted point still moves a data file's last commit. Keeping the committed
    figure's stamp then leaves the figure as committed; any other change to the figure takes the new stamp.
    """
    r = subprocess.run(["git", "--no-optional-locks", "-C", os.path.dirname(os.path.abspath(path)), "show",
                        "HEAD:./" + os.path.basename(path)], capture_output=True)
    if r.returncode:
        return svg
    old = r.stdout.decode("utf-8")
    i = svg.find(stamp)
    pre, post = svg[:i], svg[i + len(stamp):]
    if i >= 0 and old.startswith(pre) and old.endswith(post) and len(old) >= len(pre) + len(post) \
            and STAMP_TEXT.fullmatch(old[len(pre):len(old) - len(post)]):
        return old
    return svg


def selftest():
    os.environ.update(GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@example.com", GIT_COMMITTER_NAME="t",
                      GIT_COMMITTER_EMAIL="t@example.com", GIT_CONFIG_GLOBAL=os.devnull,
                      GIT_CONFIG_SYSTEM=os.devnull)
    fails = []

    def run(*args, cwd):
        subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True)

    def put(name, text):
        with open(os.path.join(repo, name), "w") as f:
            f.write(text)

    def commit(msg, *names):
        run("add", *names, cwd=repo)
        run("commit", "-q", "-m", msg, cwd=repo)
        return _git(repo, "rev-parse", "HEAD")

    def check(name, got, want):
        print(f"{'ok  ' if got == want else 'FAIL'} {name}: {got!r}" + ("" if got == want else f" (want {want!r})"))
        if got != want:
            fails.append(name)

    with tempfile.TemporaryDirectory(prefix="data_stamp_") as tmp:
        repo = os.path.join(tmp, "r")
        os.mkdir(repo)
        run("init", "-q", cwd=repo)
        put("a.csv", "1\n")
        put("b.csv", "1\n")
        c1 = commit("c1", "a.csv", "b.csv")
        put("b.csv", "2\n")
        c2 = commit("c2", "b.csv")
        put("u.txt", "x\n")
        c3 = commit("c3", "u.txt")
        A = ABBREV
        check("a.csv is c1, though HEAD is c3", data_stamp("a.csv", repo=repo), c1[:A])
        check("b.csv is c2", data_stamp("b.csv", repo=repo), c2[:A])
        check("a.csv and b.csv together are the newer, c2", data_stamp("a.csv", "b.csv", repo=repo), c2[:A])
        check("pathspec exclude", data_stamp(".", ":(exclude)u.txt", repo=repo), c2[:A])
        run("config", "core.abbrev", "4", cwd=repo)
        check("length ignores core.abbrev 4", data_stamp("a.csv", repo=repo), c1[:A])
        run("config", "core.abbrev", "12", cwd=repo)
        check("length ignores core.abbrev 12", data_stamp("a.csv", repo=repo), c1[:A])
        check("abbrev=7 asked for", data_stamp("a.csv", repo=repo, abbrev=7), c1[:7])
        put("a.csv", "changed\n")
        check("modified file gets +", data_stamp("a.csv", repo=repo), c1[:A] + "+")
        check("modified a.csv leaves b.csv clean", data_stamp("b.csv", repo=repo), c2[:A])
        run("add", "a.csv", cwd=repo)
        check("staged change gets +", data_stamp("a.csv", repo=repo), c1[:A] + "+")
        run("checkout", "-q", "HEAD", "--", "a.csv", cwd=repo)
        check("restored file loses +", data_stamp("a.csv", repo=repo), c1[:A])
        put("new.csv", "n\n")
        check("untracked file", data_stamp("new.csv", repo=repo), "uncommitted")
        check("not a checkout", data_stamp("a.csv", repo=tmp), "unknown")
        # a shallow clone's oldest commit looks like it added every file, so a stamp naming it is unknown
        for depth, name, want in ((1, "u.txt", "unknown"), (2, "b.csv", "unknown"), (2, "a.csv", "unknown"),
                                  (2, "u.txt", c3[:A])):
            clone = os.path.join(tmp, f"d{depth}")
            if not os.path.isdir(clone):
                run("clone", "-q", "--depth", str(depth), "file://" + repo, clone, cwd=tmp)
            check(f"depth {depth} clone, {name}", data_stamp(name, repo=clone), want)
    print("FAILED: " + ", ".join(fails) if fails else "all checks passed")
    return 1 if fails else 0


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--mutate=")]
    for a in sys.argv[1:]:
        if a.startswith("--mutate="):
            MUTATE = a.split("=", 1)[1]
    if args[:1] == ["selftest"]:
        sys.exit(selftest())
    if not args:
        sys.exit(__doc__)
    print(data_stamp(*args))
