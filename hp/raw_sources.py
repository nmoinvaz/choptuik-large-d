#!/usr/bin/env python3
"""The raw-data folders that the low-D exporters read and that hp/pinned_raw.sh overlays: one registry, data/raw_sources.csv.

    cd hp && python3 raw_sources.py check [--raw=CLONE] [--rev=origin/main] [--mutate=missing|unregister]
    cd hp && python3 raw_sources.py add PATH --reader=READER --role=ROLE [--issue=#N] [--overlay=0|1] [--note=TEXT]
                                        [--raw=CLONE] [--rev=origin/main]
    cd hp && python3 raw_sources.py overlay [--second] [--raw=CLONE] [--rev=origin/main]
    cd hp && python3 raw_sources.py selftest [--mutate=exists|discover|holds|second]

data/raw_sources.csv has one row per path of the raw-data repository (a folder, a subfolder, a file, or a pattern with *):
  path     the path, relative to the repository's root
  reader   export_lowD: role raw_tasks (RAW_TASKS: *points*.jsonl), raw_files (RAW_FILES: one record file), relayout
           (RELAYOUT_TASKS: m64_D*.npz) or lifts (LIFT_TASKS: out/lift_D*_points.jsonl)
           export_tilted_lowD: role pilot, re-noded, half-node or horizon-node (FOLDERS: the chart of its *_D*_M*.json
           solves)
           pinned_raw: a path another script reads (export_delta_all, freezing_cut, kf21_rows, export_lowD's tau records,
           which keep their own names), listed here only for the overlay; its role names that script
           export_gamma_tilted: role rii_row (one rii.py output file, the reading at its D and M) or rii_check (one
           file, a second run at a reading's D and M)
           export_gamma_form_s: role reading (one form_s_gamma.py output file, a line a D)
           export_mchange_floor: role floor (a folder holding one pilot.py solve that ends at a residual floor, its
           *_D*_M*.json and .jsonl)
           export_fft_checks: role fft_log (one log of hp/fft_dmat_check.py, D's FFT form against the dense products)
           export_walk_cost: role profile (one macOS sample of the f64 Jacobian); it reads the walk points from
           export_tilted_lowD's rows
           chart_offsets: role renewal (a folder of a chart renewal of the h22 walk, renew.sh's OUT, holding its
           chart_map.txt; i1153/chart2_offsets.py)
  overlay  1 when hp/pinned_raw.sh checks the path out from origin/main over its pinned commit (pin= in that script),
           0 when the pinned commit holds it as read (export_lowD and pinned_raw) or update_delta.py does not read it
  issue, note  where the folder comes from (the issue, the raw commit the table was built from, what it holds)
The readers take the rows of their roles in the file's order. CLONE is a clone of the raw-data repository (default
../../choptuik-large-d-raw); only git objects are read (git ls-tree REV), so the clone needs a fetch, never a checkout.
A path may also be in the second raw-data repository (--raw2=CLONE2, default ../../choptuik-large-d-raw2, left out when
that clone is not there). Only the readers that update_delta.py runs on the pinned tree and export_gamma_form_s find it
there, so add refuses such a path for any other reader.

check: every registered path is in REV (a pattern must match a folder there), and every path of export_lowD and
pinned_raw with overlay 0 is in the pinned commit, or the pinned tree would lack it; exit 1 otherwise. It lists, without
failing, each folder in REV that a reader would take but the registry does not name (DISCOVER: a folder holding
out/lift_D*_points.jsonl or m64_D*.npz, or one under I1153-* holding *_D*_M*.json), other than a subfolder of a
registered path. --mutate=missing registers a path that is not there (exit 1); --mutate=unregister drops the last lifts
row: the check must then list it and exit 1 (exit 0 if it is not listed).
add: puts in a row after the last of its reader and role, after checking that PATH is in REV and holds what its role
reads (HOLDS), and rewrites the file with csv's minimal quoting; the default overlay is 1 when the pinned commit does
not hold the path. It refuses a path the registry has for that reader and role, and an overlay 0 that check would
refuse. Exit 1 and nothing written on a refusal.
overlay: the paths hp/pinned_raw.sh checks out, one per line, each pattern expanded against REV's folders: those of the
first repository, or with --second those of the second.
selftest: check, add and overlay on a planted path list, with the outcomes fixed here; each --mutate breaks one of them
(exists: every path counts as present; discover: no folder is listed; holds: add takes a folder that holds nothing of its
role; second: every path counts as the first repository's) and the selftest must then fail.
"""
import csv
import fnmatch
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "data", "raw_sources.csv")
RAW = os.path.join(HERE, "..", "..", "choptuik-large-d-raw")
RAW2 = RAW + "2"
PINNED_SH = os.path.join(HERE, "pinned_raw.sh")
PINNED_READERS = ("export_lowD", "pinned_raw")     # the readers update_delta.py runs on the pinned tree
SECOND_READERS = PINNED_READERS + ("export_gamma_form_s",)   # those that find a path of the second repository
COLS = ["path", "reader", "role", "overlay", "issue", "note"]
ROLES = {"export_lowD": ("raw_tasks", "raw_files", "relayout", "lifts", "tilted"),
         "export_tilted_lowD": ("pilot", "re-noded", "half-node", "horizon-node"),
         "pinned_raw": ("export_delta_all", "freezing_cut", "kf21_rows", "export_lowD tau"),
         "export_gamma_tilted": ("rii_row", "rii_check"),
         "export_gamma_form_s": ("reading",),
         "export_mchange_floor": ("floor",),
         "export_fft_checks": ("fft_log",),
         "export_walk_cost": ("profile",),
         "chart_offsets": ("renewal",)}
# the roles whose path is one file, which must be in the tree as named
FILE_ROLES = ("raw_files", "rii_row", "rii_check", "reading", "fft_log", "profile")
# what a path of a role must hold (a pattern under it), for add; raw_files names the file itself
HOLDS = {"raw_tasks": "*points*.jsonl", "relayout": "m64_D*.npz", "lifts": "out/lift_D*_points.jsonl",
         "pilot": "*_D*_M*.json", "re-noded": "*_D*_M*.json", "half-node": "*_D*_M*.json",
         "horizon-node": "*_D*_M*.json", "floor": "*_D*_M*.json",
         "tilted": "pilot_D*_M*.json", "renewal": "chart_map.txt"}
# the folders a reader would take, found from the files in them: (reader, roles, the folder's prefix, the file pattern under it)
# the readers that expand a path with * (export_lowD reads each path as written)
PATTERN_READERS = ("export_tilted_lowD", "pinned_raw")
GIT_LOCATION_VARS = ("GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE", "GIT_OBJECT_DIRECTORY", "GIT_COMMON_DIR",
                     "GIT_ALTERNATE_OBJECT_DIRECTORIES", "GIT_NAMESPACE")
DISCOVER = (("export_lowD", ("lifts",), "", "out/lift_D*_points.jsonl"),
            ("export_lowD", ("relayout",), "", "m64_D*.npz"),
            ("export_tilted_lowD", ("pilot", "re-noded", "half-node", "horizon-node"), "I1153-", "*_D*_M*.json"))
MUTATE = None


def load(path=CSV):
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        if r["reader"] not in ROLES or r["role"] not in ROLES[r["reader"]]:
            sys.exit(f"raw_sources: {path}: {r['path']}: reader {r['reader']!r} with role {r['role']!r} is not one of {ROLES}")
    return rows


def paths(reader, role=None, path=CSV):
    """the registered paths of a reader (and role), in the file's order"""
    out = [r["path"] for r in load(path) if r["reader"] == reader and (role is None or r["role"] == role)]
    bad = [p for p in out if "*" in p and reader not in PATTERN_READERS]
    if bad:
        sys.exit(f"raw_sources: {reader} takes no patterns, but the registry gives it {bad}")
    return out


def pairs(reader, path=CSV):
    """(path, role) of a reader's rows, in the file's order"""
    return [(r["path"], r["role"]) for r in load(path) if r["reader"] == reader]


def pin(sh=PINNED_SH):
    """the raw commit hp/pinned_raw.sh checks out before its overlays (its line pin=HASH)"""
    m = re.search(r"^pin=([0-9a-f]{7,40})$", open(sh).read(), re.M)
    if not m:
        sys.exit(f"raw_sources: {sh} has no line pin=HASH")
    return m.group(1)


def tree(raw, rev):
    """(files, folders) of the raw repository at rev, as sets of paths"""
    # a caller's GIT_DIR and the like would point git at another repository than raw
    env = {k: v for k, v in os.environ.items() if k not in GIT_LOCATION_VARS}
    out = subprocess.run(["git", "-C", raw, "ls-tree", "-r", "--name-only", rev], capture_output=True, text=True, env=env)
    if out.returncode:
        sys.exit(f"raw_sources: git ls-tree {rev} in {raw} failed: {out.stderr.strip()}")
    files = set(out.stdout.splitlines())
    folders = {f.rsplit("/", i)[0] for f in files for i in range(1, f.count("/") + 1)}
    return files, folders


def present(p, files, folders):
    """whether the path (or, with *, at least one folder or file it matches) is in the tree"""
    if MUTATE == "exists":
        return True
    if "*" in p:
        n = p.count("/")
        return any(x.count("/") == n and fnmatch.fnmatch(x, p) for x in folders | files)
    return p in files or p in folders


def holds(p, role, files, folders):
    """whether the path holds what its role reads"""
    if MUTATE == "holds":
        return present(p, files, folders)
    if role in FILE_ROLES or role not in HOLDS:
        return p in files if role in FILE_ROLES else present(p, files, folders)
    base = [x for x in folders if fnmatch.fnmatch(x, p)] if "*" in p else [p]
    return any(fnmatch.fnmatch(f, b + "/" + HOLDS[role]) and f.count("/") == b.count("/") + HOLDS[role].count("/") + 1
               for b in base for f in files if f.startswith(b + "/"))


def registered(folder, reader, roles, rows):
    return any(r["reader"] == reader and r["role"] in roles and (folder == r["path"] or fnmatch.fnmatch(folder, r["path"]))
               for r in rows)


def inside(folder, rows):
    """whether the folder lies under a registered path (a run's diag/ or inputs/ subfolder, which no reader descends into)"""
    return any(folder.startswith(r["path"] + "/") or fnmatch.fnmatch(folder, r["path"] + "/*") for r in rows)


def unregistered(rows, files):
    """(folder, reader, roles) of every folder a reader would take that no row names, other than one inside a registered path"""
    if MUTATE == "discover":
        return []
    out = set()
    for reader, roles, prefix, pat in DISCOVER:
        depth = pat.count("/") + 1
        for f in files:
            if not f.startswith(prefix):
                continue
            parts = f.split("/")
            if len(parts) <= depth:
                continue
            folder = "/".join(parts[:-depth])
            if fnmatch.fnmatch("/".join(parts[-depth:]), pat) and not registered(folder, reader, roles, rows) and not inside(folder, rows):
                out.add((folder, reader, "/".join(roles)))
    return sorted(out)


def unpinned(row, pinned):
    """whether an overlay-0 row of a pinned reader is absent from the pinned tree (files, folders)"""
    return row["overlay"] == "0" and row["reader"] in PINNED_READERS and not present(row["path"], *pinned)


def check(rows, files, folders, pinned):
    """(missing, unpinned, unlisted)"""
    missing = [r["path"] for r in rows if not present(r["path"], files, folders)]
    return missing, [r["path"] for r in rows if unpinned(r, pinned)], unregistered(rows, files)


def in_second(p, second):
    """whether the second repository, a tree (files, folders), holds the path"""
    return MUTATE != "second" and (p in second[0] or p in second[1])


def overlay(rows, files, folders, keep=lambda p: True):
    """the paths hp/pinned_raw.sh checks out from origin/main of one repository, patterns expanded against its folders;
    keep says whether a path without a pattern is that repository's"""
    out = []
    for r in rows:
        if r["overlay"] != "1" or ("*" not in r["path"] and not keep(r["path"])):
            continue
        p = r["path"]
        if "*" in p:
            n = p.count("/")
            out += sorted(x for x in folders if x.count("/") == n and fnmatch.fnmatch(x, p))
        else:
            out.append(p)
    return list(dict.fromkeys(out))


def insert(rows, row):
    """rows with row after the last row of its reader and role (so it is the last path that reader takes for that role),
    or at the end"""
    i = max((i for i, r in enumerate(rows) if (r["reader"], r["role"]) == (row["reader"], row["role"])), default=len(rows) - 1)
    return rows[:i + 1] + [row] + rows[i + 1:]


def save(rows, path=CSV):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def add_row(rows, p, opt, files, folders, pinned=None, second=(set(), set())):
    """(row, problems) for a new registry row; files and folders are both repositories', pinned is the pinned commit's tree
    (files, folders) and second the second repository's"""
    reader, role = opt.get("reader", ""), opt.get("role", "")
    bad = []
    if reader not in ROLES or role not in ROLES[reader]:
        bad.append(f"reader {reader!r} with role {role!r} is not one of {ROLES}")
    elif any(r["path"] == p and r["reader"] == reader and r["role"] == role for r in rows):
        bad.append(f"{p} is registered already for {reader} {role}")
    elif "*" in p and reader not in PATTERN_READERS:
        bad.append(f"{p} is a pattern, which {reader} does not expand")
    elif not present(p, files, folders):
        bad.append(f"{p} is not in the raw tree")
    elif not holds(p, role, files, folders):
        bad.append(f"{p} holds nothing that {reader} reads as {role} ({HOLDS.get(role, 'the file itself')})")
    if reader not in SECOND_READERS and in_second(p, second):
        bad.append(f"{p} is in the second raw-data repository, which {reader} does not read")
    ov = opt.get("overlay")
    if ov is None:
        ov = "0" if present(p, *pinned) else "1"
    if ov not in ("0", "1"):
        bad.append(f"overlay {ov!r} is not 0 or 1")
    row = dict(path=p, reader=reader, role=role, overlay=ov, issue=opt.get("issue", ""), note=opt.get("note", ""))
    if not bad and unpinned(row, pinned):
        bad.append(f"{p} is not in the pinned commit, so {reader} needs overlay 1")
    return row, bad


def selftest():
    """check, add and overlay on a planted tree: the outcomes fixed here"""
    files = {"I9-a/out/lift_D3.1_points.jsonl", "I9-b/out/lift_D3.2_points.jsonl", "I9-c/notes.txt", "I9-d/sub/out/lift_D4_points.jsonl",
             "I8-r/m64_D5.0.npz", "I1153-x/m1/D3.10/t_D3.1_M320.json", "I1153-x/m1/D3.20/t_D3.2_M320.json", "I1153-x/m2/t_D3.3_M384.json",
             "I7-f/rec.jsonl", "I9-a/diag/out/lift_D3.1_points.jsonl"}
    folders = {f.rsplit("/", i)[0] for f in files for i in range(1, f.count("/") + 1)}
    rows = [dict(path=p, reader=rd, role=ro, overlay=ov, issue="", note="") for p, rd, ro, ov in (
        ("I9-a", "export_lowD", "lifts", "1"), ("I9-d/sub", "export_lowD", "lifts", "1"), ("I9-gone", "export_lowD", "lifts", "1"),
        ("I8-r", "export_lowD", "relayout", "0"), ("I1153-x/m1/D*", "export_tilted_lowD", "re-noded", "0"),
        ("I7-f/rec.jsonl", "export_lowD", "raw_files", "1"), ("I9-*", "pinned_raw", "export_delta_all", "1"))]
    pinned = ({"I8-r/m64_D5.0.npz"}, {"I8-r"})
    rows.append(dict(path="I9-b", reader="export_lowD", role="lifts", overlay="0", issue="", note=""))
    _, unpin, _ = check(rows, files, folders, pinned)
    rows.pop()
    missing, _, unlisted = check(rows, files, folders, pinned)
    want_un = [("I1153-x/m2", "export_tilted_lowD", "pilot/re-noded/half-node/horizon-node"), ("I9-b", "export_lowD", "lifts")]
    ok1 = missing == ["I9-gone"] and unpin == ["I9-b"]
    ok2 = unlisted == want_un
    good, bad_good = add_row(rows, "I9-b", dict(reader="export_lowD", role="lifts", issue="#1"), files, folders, pinned)
    _, bad_c = add_row(rows, "I9-c", dict(reader="export_lowD", role="lifts"), files, folders, pinned)
    _, bad_dup = add_row(rows, "I9-a", dict(reader="export_lowD", role="lifts"), files, folders, pinned)
    _, bad_gone = add_row(rows, "I9-zz", dict(reader="export_lowD", role="lifts"), files, folders, pinned)
    _, bad_ov = add_row(rows, "I9-b", dict(reader="export_lowD", role="lifts", overlay="0"), files, folders, pinned)
    _, bad_pat = add_row(rows, "I9-*", dict(reader="export_lowD", role="lifts"), files, folders, pinned)
    placed = [r["path"] for r in insert(rows, good)]
    ok3 = (not bad_good and good["overlay"] == "1" and all((bad_c, bad_dup, bad_gone, bad_ov, bad_pat))
           and placed[:4] == ["I9-a", "I9-d/sub", "I9-gone", "I9-b"] and len(placed) == len(rows) + 1)
    ov = overlay(rows, files, folders)
    ok4 = ov == ["I9-a", "I9-d/sub", "I9-gone", "I7-f/rec.jsonl", "I9-b", "I9-c", "I9-d"]      # overlay 1 rows in order, I9-* expanded, repeats dropped
    second = ({"I10-a/out/lift_D3.4_points.jsonl"}, {"I10-a", "I10-a/out"})
    files2, folders2 = files | second[0], folders | second[1]
    ten, bad_ten = add_row(rows, "I10-a", dict(reader="export_lowD", role="lifts"), files2, folders2, pinned, second)
    _, bad_other = add_row(rows, "I10-a", dict(reader="export_tilted_lowD", role="pilot"), files2, folders2, pinned, second)
    more = rows + [ten]
    split = (overlay(more, files, folders, lambda p: not in_second(p, second)), overlay(more, *second, lambda p: in_second(p, second)))
    ok5 = (not bad_ten and any("second" in b for b in bad_other) and split == (ov, ["I10-a"])
           and "I10-a" not in check(more, files2, folders2, pinned)[0] and "I10-a" in check(more, files, folders, pinned)[0])
    for ok, what in ((ok1, f"a registered path not in the tree is missing: {missing}; an overlay-0 lift not pinned: {unpin}"),
                     (ok2, f"the unregistered lift folder and tilted folder are listed: {unlisted}"),
                     (ok3, f"add takes I9-b, after the other lifts ({bad_good or 'ok'}) and refuses a folder with no lift records, a duplicate, an absent path, "
                           f"an unpinned overlay 0 and a pattern for export_lowD ({len([b for b in (bad_c, bad_dup, bad_gone, bad_ov, bad_pat) if b])} of 5)"),
                     (ok4, f"overlay expands the pattern: {ov}"),
                     (ok5, f"a folder of the second repository is registered for export_lowD only and overlaid from there: {split[1]}")):
        print(f"{'ok  ' if ok else 'FAIL'} {what}")
    good_all = ok1 and ok2 and ok3 and ok4 and ok5
    print(f"selftest: {'PASS' if good_all else 'FAIL'}" + (f" (mutation {MUTATE})" if MUTATE else ""))
    return 0 if good_all else 1


def main():
    global MUTATE
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    MUTATE = opt.pop("mutate", None)
    raw, raw2, rev = opt.pop("raw", RAW), opt.pop("raw2", RAW2), opt.pop("rev", "origin/main")
    if not args or args[0] not in ("check", "add", "overlay", "selftest"):
        print(__doc__)
        return 2
    if args[0] == "selftest":
        return selftest()
    rows = load()
    first = tree(raw, rev)
    second = tree(raw2, "origin/main") if os.path.isdir(raw2) else (set(), set())
    files, folders = first[0] | second[0], first[1] | second[1]
    if args[0] == "overlay":
        out = (overlay(rows, *second, lambda p: in_second(p, second)) if "--second" in sys.argv
               else overlay(rows, *first, lambda p: not in_second(p, second)))
        print("".join(p + "\n" for p in out), end="")
        return 0
    if args[0] == "check":
        if MUTATE == "missing":
            rows.append(dict(path="I0-planted/missing", reader="export_lowD", role="lifts", overlay="1", issue="", note=""))
        dropped = None
        if MUTATE == "unregister":
            i = max(i for i, r in enumerate(rows) if r["role"] == "lifts")
            dropped = rows.pop(i)["path"]
        missing, unpin, unlisted = check(rows, files, folders, tree(raw, pin()))
        for p in missing:
            print(f"MISSING: {p} is registered but not in {rev}")
        for p in unpin:
            print(f"MISSING: {p} has overlay 0 but is not in the pinned commit {pin()}")
        for folder, reader, roles in unlisted:
            print(f"UNREGISTERED: {folder} ({reader} {roles})")
        caught = dropped is not None and any(f == dropped for f, _, _ in unlisted)
        if dropped:
            print(f"control: the dropped lifts row {dropped} is {'listed' if caught else 'NOT LISTED'}")
        print(f"verify: {len(rows)} registered paths, {len(missing) + len(unpin)} problems, {len(unlisted)} unregistered folders listed"
              + (f" (mutation {MUTATE})" if MUTATE else ""))
        return 1 if missing or unpin or caught else 0
    if len(args) != 2:
        print("add takes one PATH")
        return 1
    unknown = [k for k in opt if k not in ("reader", "role", "issue", "overlay", "note")]
    pinned = tree(raw, pin())
    row, bad = add_row(rows, args[1].strip("/"), opt, files, folders, pinned, second)
    bad += [f"unknown option --{k}" for k in unknown]
    for b in bad:
        print(f"REFUSED: {b}")
    if bad:
        print("verify: nothing written")
        return 1
    save(insert(rows, row))
    print(f"added: {','.join(row[c] for c in COLS)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
