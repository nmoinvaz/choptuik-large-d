#!/usr/bin/env python3
"""Compare the step 5 outputs of #1159 (step5_run.py folders) between machines, and with the stored files.

    python3 step5_compare.py compare --stage=N --sha=PREFIX [--stored=solver/proof] [--only=ID,..] FOLDER FOLDER [FOLDER ...]
    python3 step5_compare.py hashes --stage=N [--only=ID,..] FOLDER       sha256 of every output and step log, as compare reads them
    python3 step5_compare.py table --stage=N [--only=ID,..] FOLDER FOLDER [FOLDER ...]   the hashes side by side (markdown)
    python3 step5_compare.py selftest

N is one stage or several (1,4). --only restricts the steps to the named ones (the fast subset of the CI, #1167): a step of the
stage that is not named is not looked at.

The criterion (S5-3): every leaf of every JSON output equal on all machines, bit for bit (a leaf is compared as the JSON text of
its value), ignoring only the wall-clock keys IGNORE_KEYS; the exit status of every step equal on all machines and equal to the
expected one; the text outputs (the declared logs/ and the step_logs/ of every step, whose first line, the command, is skipped) equal after the
times (`[N s]`, `N s`) are removed and the one known double-precision diagnostic (DIAG) is masked, where a difference is listed
for a person to read and fails the comparison. S5-4: the `fixed_point_M.py` hash printed in every box and written in every
README equals --sha; no output holds the path of a machine's own work copy or home (ABSPATH). --stored (S5-5) only reports, per JSON output, how many leaves differ from the stored file: it never fails.
Exit status 0 only if every check holds.
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import step5_inventory as INV  # noqa: E402

IGNORE_KEYS = {"sec", "sec_per_step", "ray_sec"}              # the only wall-clock keys in the stored JSON files
TIMES = [(re.compile(r"\[\s*\d+(\.\d+)?\s*s\]"), "[T s]"), (re.compile(r"(?<=[ ,(])\d+(\.\d+)? s\b"), "T s")]
# the one double-precision diagnostic known to vary with the platform: item (b) of lemma6_usys_M.py's self-test compares the ball
# system with the numpy solver inner_np (double precision), so its value is the rounding noise of numpy's convolutions (3.3e-16 on
# arm64, 3.5e-16 on x86-64 in stage 2). It is not a certificate quantity; only the number after "(b)" is masked.
DIAG = [(re.compile(r"\(b\) [0-9.]+e[-+]\d+ ok"), "(b) X ok")]
# Windows prints a repository path with a backslash (os.path.join); only the separator after one of the repository's own directories is mapped
SEP = [(re.compile(r"\b(data|lemmas_M_runs|logs|lemma6b1_runs[A-Za-z0-9_]*)\\"), r"\1/")]


def leaves(x, p=""):
    if isinstance(x, dict):
        for k in sorted(x):
            yield from leaves(x[k], f"{p}/{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from leaves(v, f"{p}[{i}]")
    else:
        yield p, json.dumps(x)


def leaves_norm(x, p=""):
    """leaves(), with the wall-clock text and the known diagnostic removed from the strings under a `tail` key (the console tail
    that mutations_M.json stores)"""
    for k, v in leaves(x, p):
        yield (k, json.dumps(norm_str(json.loads(v)))) if "/tail[" in k or k.endswith("/tail") else (k, v)


def load_leaves(path):
    d = dict(leaves_norm(json.load(open(path, encoding="utf-8"))))
    return {k: v for k, v in d.items() if re.split(r"[/\[]", k.rstrip("]"))[-1] not in IGNORE_KEYS and k.rsplit("/", 1)[-1] not in IGNORE_KEYS}


ABSPATH = re.compile(r"(?:[A-Za-z]:\\|/Users/|/home/)")             # the path of a machine's own work copy or home


def norm_str(t):
    for rx, rep in TIMES + DIAG + SEP:
        t = rx.sub(rep, t)
    return t


def norm_text(path, skip_first=False):
    t = open(path, "rb").read().decode("utf-8", "replace").replace("\r", "")
    lines = norm_str(t).split("\n")
    return lines[1:] if skip_first else lines          # a step log's first line is the command with this machine's paths


def exits(folder):
    f = os.path.join(folder, "exits.tsv")
    out = {}
    if os.path.exists(f):
        for ln in open(f, encoding="utf-8").read().splitlines()[1:]:
            c = ln.split("\t")
            out[c[0]] = (c[1], c[2])
    return out


def box_sha(path):
    try:
        d = json.load(open(path, encoding="utf-8"))
        m = re.search(r"sha256 ([0-9a-f]{16})", json.dumps(d.get("start", "")))
        return m.group(1) if m else None
    except (OSError, ValueError, AttributeError):
        return None


def chosen_steps(stage, only=None):
    """the steps of one stage or of several (a list or a set of stage numbers), or of the named ids among them. Exits on an id that is not
    a step of those stages and on an empty selection: a misspelled --only would otherwise compare nothing and pass"""
    stages = set(stage) if isinstance(stage, (list, tuple, set)) else {stage}
    here = [s for s in INV.STEPS if s["stage"] in stages]
    unknown = sorted(set(only or ()) - {s["id"] for s in here})
    if unknown:
        raise SystemExit(f"step5_compare: not steps of stage {sorted(stages)}: {unknown}")
    steps = [s for s in here if only is None or s["id"] in only]
    if not steps:
        raise SystemExit(f"step5_compare: no steps in stage {sorted(stages)}" + (f" among {sorted(only)}" if only is not None else ""))
    return steps


def compare(folders, stage, sha=None, stored=None, verbose=True, only=None):
    """list of problems (empty: all checks hold)"""
    probs = []
    steps = chosen_steps(stage, only)
    outs = [(o, s["id"]) for s in steps for o in s["out"]]
    ex = [exits(f) for f in folders]
    for s in steps:
        rows = [e.get(s["id"]) for e in ex]
        if any(r is None for r in rows):
            probs.append(f"step {s['id']}: no exit status in {[os.path.basename(os.path.dirname(f)) for f, r in zip(folders, rows) if r is None]}")
            continue
        if len({r[0] for r in rows}) > 1:
            probs.append(f"step {s['id']}: the exit status differs between machines: {[r[0] for r in rows]}")
        elif s["exp"] is not None and rows[0][0] != str(s["exp"]):
            probs.append(f"step {s['id']}: exit {rows[0][0]} on all machines, {s['exp']} expected")
    nfile = nleaf = 0
    for o, sid in outs:
        paths = [os.path.join(f, o) for f in folders]
        have = [os.path.exists(p) for p in paths]
        if not any(have) and s["exp"] not in (0, None):
            continue
        if not all(have):
            if any(e.get(sid, ("", ""))[0] == "0" for e in ex):
                probs.append(f"{o}: missing in {[os.path.basename(os.path.dirname(f)) for f, h in zip(folders, have) if not h]}")
            continue
        nfile += 1
        if o.endswith(".json"):
            ls = [load_leaves(p) for p in paths]
            nleaf += len(ls[0])
            for i in range(1, len(ls)):
                d = sorted(k for k in set(ls[0]) | set(ls[i]) if ls[0].get(k) != ls[i].get(k))
                if d:
                    probs.append(f"{o}: {len(d)} leaves differ between {os.path.basename(folders[0])} and {os.path.basename(folders[i])}, first {d[:2]}")
            if sha is not None and box_sha(paths[0]) is not None and any(box_sha(p) != sha for p in paths):
                probs.append(f"{o}: the recorded fixed_point_M.py hash is {[box_sha(p) for p in paths]}, not {sha}")
        else:
            ts = [norm_text(p) for p in paths]
            for i in range(1, len(ts)):
                d = [(k, a, b) for k, (a, b) in enumerate(zip(ts[0], ts[i])) if a != b] + ([(-1, "", "")] if len(ts[0]) != len(ts[i]) else [])
                if d:
                    probs.append(f"{o}: {len(d)} text lines differ between machine 0 and {i}, first {d[0][1][:70]!r} / {d[0][2][:70]!r}")
    for o, _ in outs:                                                     # a leaf or a line that holds a machine's own path
        for f in folders:
            p = os.path.join(f, o)
            if os.path.exists(p):
                txt = open(p, "rb").read().decode("utf-8", "replace")
                m = ABSPATH.search(txt)
                if m:
                    probs.append(f"{o}: holds a machine path ({txt[max(0, m.start() - 20):m.end() + 40]!r}) in {os.path.basename(os.path.dirname(f))}")
                    break
    nlog = 0
    for s_ in steps:                                                  # the output of every command, first line (the command) aside
        ps = [os.path.join(f, "step_logs", s_["id"] + ".log") for f in folders]
        if not all(os.path.exists(p) for p in ps):
            probs.append(f"step_logs/{s_['id']}.log: missing in {[os.path.basename(os.path.dirname(f)) for f, p in zip(folders, ps) if not os.path.exists(p)]}")
            continue
        nlog += 1
        ts = [norm_text(p, skip_first=True) for p in ps]
        for i in range(1, len(ts)):
            d = [(k, a, b) for k, (a, b) in enumerate(zip(ts[0], ts[i])) if a != b] + ([(-1, "", "")] if len(ts[0]) != len(ts[i]) else [])
            if d:
                probs.append(f"step_logs/{s_['id']}.log: {len(d)} lines differ between machine 0 and {i}, first {d[0][1][:80]!r} / {d[0][2][:80]!r}")
    for f in folders:
        rd = os.path.join(f, "README.md")
        if sha is not None and os.path.exists(rd) and f"sha256 prefix: {sha}" not in open(rd, encoding="utf-8").read():
            probs.append(f"{f}/README.md does not record the fixed_point_M.py hash {sha}")
    if stored:
        diff = {}
        for o, _ in outs:
            if o.endswith(".json") and os.path.exists(os.path.join(folders[0], o)):
                so = o.replace("_s5", "_")                                    # a refine test (tag s5a) against the stored tag a
                if not os.path.exists(os.path.join(stored, so)):
                    continue
                a, b = load_leaves(os.path.join(folders[0], o)), load_leaves(os.path.join(stored, so))
                diff[o] = len([k for k in set(a) | set(b) if a.get(k) != b.get(k)])
        if verbose:
            print("against the stored files (S5-5, report only): leaves that differ, per JSON output")
            for o, n in sorted(diff.items()):
                print(f"  {n:6d}  {o}")
    if verbose:
        print(f"{len(folders)} folders, stage {stage}: {len(steps)} steps, {nfile} output files and {nlog} step logs compared, {nleaf} JSON leaves "
              f"per machine, {len(probs)} problems")
    return probs


def digest(path, log=False):
    """sha256 of a file as compare reads it: a JSON by its leaves (the wall-clock keys dropped), a text by its lines (the times
    masked, the separators mapped; a step log without its first line, the command)"""
    import hashlib
    if path.endswith(".json") and not log:
        txt = "\n".join(f"{k}\t{v}" for k, v in sorted(load_leaves(path).items()))
    else:
        txt = "\n".join(norm_text(path, skip_first=log))
    return hashlib.sha256(txt.encode("utf-8")).hexdigest()


def hashes(folder, stage, only=None):
    """[(file, step id, sha256)] of every output and step log of the chosen steps that the folder holds, in the order of the steps"""
    out = []
    for s in chosen_steps(stage, only):
        for o in s["out"]:
            p = os.path.join(folder, o)
            if os.path.exists(p):
                out.append((o, s["id"], digest(p)))
        p = os.path.join(folder, "step_logs", s["id"] + ".log")
        if os.path.exists(p):
            out.append(("step_logs/" + s["id"] + ".log", s["id"], digest(p, log=True)))
    return out


def table(folders, stage, only=None, width=16):
    """markdown: one row per file, the first `width` digits of each folder's sha256 and whether they are all the same; the number of
    files whose digests differ is the second value. A row for every file the chosen steps owe (their outputs, which an expected-failure
    step need not write unless some folder has it, and their step logs), so a file that no folder holds is a row of `missing`"""
    hs = [{f: h for f, _, h in hashes(fo, stage, only)} for fo in folders]
    owed = []
    for s in chosen_steps(stage, only):
        owed += [o for o in s["out"] if s["exp"] in (0, None) or any(o in h for h in hs)] + ["step_logs/" + s["id"] + ".log"]
    files = owed + [f for h in hs for f in h]
    names = [os.path.basename(os.path.dirname(os.path.abspath(fo))) + "/" + os.path.basename(os.path.abspath(fo)) for fo in folders]
    lines = ["| file | " + " | ".join(names) + " | |", "|---|" + "---|" * (len(folders) + 1)]
    bad = 0
    for f in dict.fromkeys(files):
        row = [h.get(f) for h in hs]
        same = all(r == row[0] for r in row) and row[0] is not None
        bad += not same
        lines.append(f"| `{f}` | " + " | ".join(f"`{r[:width]}`" if r else "missing" for r in row) + f" | {'equal' if same else '**DIFFERENT**'} |")
    return "\n".join(lines), bad


def selftest():
    import shutil
    import tempfile
    ok = True

    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'ok  ' if cond else 'FAIL'} {name}")

    tmp = tempfile.mkdtemp(prefix="step5_cmp_")
    st = 98
    INV.STEPS.append(dict(stage=st, id="x", cmd="", exp=0, est=None, after=[], out=["data/x.json", "logs/x.log"], doc="", note=""))
    INV.STEPS.append(dict(stage=st, id="y", cmd="", exp=1, est=None, after=[], out=["data/y.json"], doc="", note=""))

    def mk(name, leaf=1, sec=5, logn=7, t="12 s", sha="abcd1234abcd1234", y_exit="1"):
        d = os.path.join(tmp, name, "step5")
        os.makedirs(os.path.join(d, "data"), exist_ok=True)
        os.makedirs(os.path.join(d, "logs"), exist_ok=True)
        json.dump({"kind": "box", "a": [1.5, leaf], "sec": sec, "start": {"start": f"series (rigorous; sha256 {sha}) x"}}, open(os.path.join(d, "data", "x.json"), "w"))
        open(os.path.join(d, "logs", "x.log"), "w").write(f"result {logn}\nwent on for {t} and [ {sec} s]\n")
        open(os.path.join(d, "exits.tsv"), "w").write(f"id\texit\texpected\tseconds\tstart\tend\nx\t0\t0\t1\t-\t-\ny\t{y_exit}\t1\t1\t-\t-\n")
        open(os.path.join(d, "README.md"), "w").write(f"# {name}: test\nfixed_point_M.py sha256 prefix: {sha}.\n")
        os.makedirs(os.path.join(d, "step_logs"), exist_ok=True)
        for sid in ("x", "y"):
            open(os.path.join(d, "step_logs", sid + ".log"), "w").write(f"cmd {name}\nsame {t}\n")
        return d

    try:
        a, b = mk("a"), mk("b", sec=99, t="400 s")
        check("equal folders, with another wall-clock key and other times, pass", not compare([a, b], st, sha="abcd1234abcd1234", verbose=False))
        c = mk("c", leaf=2)
        p = compare([a, c], st, verbose=False)
        check("control: one leaf changed in one machine's JSON is reported", any("1 leaves differ" in x for x in p))
        d = mk("d", logn=8)
        check("control: one number changed in a text output is reported", any("text lines differ" in x for x in compare([a, d], st, verbose=False)))
        e = mk("e")
        os.remove(os.path.join(e, "data", "x.json"))
        check("control: a missing output is reported", any("missing" in x for x in compare([a, e], st, verbose=False)))
        f = mk("f", sha="0000000000000000")
        check("control: a box with another fixed_point_M.py hash is reported", any("hash" in x for x in compare([a, f], st, sha="abcd1234abcd1234", verbose=False)))
        g = mk("g", y_exit="0")
        check("control: another exit status is reported", any("exit" in x for x in compare([a, g], st, verbose=False)))
        h = mk("h")
        os.remove(os.path.join(h, "exits.tsv"))
        check("control: a folder without exit statuses is reported", any("no exit status" in x for x in compare([a, h], st, verbose=False)))
        pth = mk("pth")
        open(os.path.join(pth, "logs", "x.log"), "w").write("start: fixed_point_M.py at /Users/nathan/work/solver/proof/fixed_point_M.py\n")
        check("control: a machine's own path in an output is reported", any("machine path" in x for x in compare([pth], st, verbose=False)))
        check("a Windows path separator after a repository directory is mapped, and nothing else about a path is",
              norm_str("start_cover_M2: data\\A_M2_box_M5_1e-10.json") == norm_str("start_cover_M2: data/A_M2_box_M5_1e-10.json")
              and norm_str("x data\\A.json") != norm_str("x data/B.json") and norm_str("a\\b") != norm_str("a/b"))
        check("only the three wall-clock keys are ignored", IGNORE_KEYS == {"sec", "sec_per_step", "ray_sec"})
        check("the diagnostic mask hides the value after (b) and nothing else",
              norm_str("(b) 3.3e-16 ok; (c) 2.6e+00 FAIL") == norm_str("(b) 3.5e-16 ok; (c) 2.6e+00 FAIL") and
              norm_str("(b) 3.3e-16 ok; (c) 2.6e+00 FAIL") != norm_str("(b) 3.3e-16 ok; (c) 2.7e+00 FAIL"))
        os.makedirs(os.path.join(a, "step_logs"), exist_ok=True)
        os.makedirs(os.path.join(b, "step_logs"), exist_ok=True)
        for fo, txt in ((a, "cmd /here/py\nresult 1 in 5 s\n"), (b, "cmd D:\\there\\py\nresult 1 in 9 s\n")):
            open(os.path.join(fo, "step_logs", "x.log"), "w").write(txt)
            open(os.path.join(fo, "step_logs", "y.log"), "w").write(txt)
        check("step logs that differ only in the command line and the times pass",
              not [x for x in compare([a, b], st, verbose=False) if "step_logs" in x])
        open(os.path.join(b, "step_logs", "y.log"), "w").write("cmd D:\\there\\py\nresult 2 in 9 s\n")
        check("control: one number changed in a step log is reported", any("step_logs/y.log" in x for x in compare([a, b], st, verbose=False)))
        INV.STEPS.append(dict(stage=st + 1, id="z", cmd="", exp=0, est=None, after=[], out=["data/z.json"], doc="", note=""))
        p1, q1 = mk("p1"), mk("q1", sec=99, t="400 s")
        check("--only: a step that is not named is not looked at (z has no exit status in the folders)",
              not compare([p1, q1], [st, st + 1], only={"x", "y"}, verbose=False)
              and any("step z" in x for x in compare([p1, q1], [st, st + 1], verbose=False)))
        check("several stages: the steps of every stage are chosen", {s["id"] for s in chosen_steps([st, st + 1])} == {"x", "y", "z"})
        hp, hq = hashes(p1, st), hashes(q1, st)
        check("hashes: folders that differ only in wall-clock keys, times and the command line have the same digests",
              hp and [h for _, _, h in hp] == [h for _, _, h in hq] and {f for f, _, _ in hp} >= {"data/x.json", "logs/x.log", "step_logs/x.log"})
        c2 = mk("c2b", leaf=2)
        check("control: one leaf changed in a JSON gives another digest, and the table marks the file",
              dict((f, h) for f, _, h in hashes(c2, st))["data/x.json"] != dict((f, h) for f, _, h in hp)["data/x.json"]
              and table([p1, c2], st)[1] == 1 and table([p1, q1], st)[1] == 0)

        def exits_with(f, *args, **kw):
            try:
                f(*args, **kw)
            except SystemExit:
                return True
            return False
        check("--only with an unknown id, and an empty selection, exit in compare, hashes and table; a valid subset does not",
              exits_with(compare, [p1, q1], st, only={"x", "nope"}, verbose=False) and exits_with(hashes, p1, st, only={"nope"})
              and exits_with(table, [p1, q1], st, only={"x", "nope"}) and exits_with(compare, [p1, q1], 97, verbose=False)
              and not exits_with(compare, [p1, q1], st, only={"x"}, verbose=False) and not exits_with(table, [p1, q1], st, only={"y"}))
        e1, e2 = os.path.join(tmp, "e1"), os.path.join(tmp, "e2")
        os.makedirs(e1)
        os.makedirs(e2)
        txt, nbad = table([e1, e2], st, only={"x"})
        check("control: two folders that hold nothing of the chosen step are not equal: every owed file is a row of `missing`",
              nbad == 3 and txt.count("missing") == 6 and "`data/x.json`" in txt and "`step_logs/x.log`" in txt and "`logs/x.log`" in txt)
        os.remove(os.path.join(q1, "logs", "x.log"))
        check("control: a file that one folder lacks is reported by the table", table([p1, q1], st)[1] == 1)
    finally:
        INV.STEPS[:] = [s for s in INV.STEPS if s["stage"] not in (st, st + 1)]
        shutil.rmtree(tmp, ignore_errors=True)
    print("SELFTEST " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


def stages_of(txt):
    return [int(x) for x in txt.split(",")]


def only_of(opts):
    return set(opts["--only"].split(",")) if "--only" in opts else None


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["selftest"]:
        sys.exit(selftest())
    if a[:1] == ["compare"]:
        opts = {x.split("=", 1)[0]: x.split("=", 1)[1] for x in a[1:] if x.startswith("--") and "=" in x}
        folders = [x for x in a[1:] if not x.startswith("--")]
        probs = compare(folders, stages_of(opts["--stage"]), opts.get("--sha"), opts.get("--stored"), only=only_of(opts))
        for p in probs:
            print("PROBLEM:", p)
        sys.exit(1 if probs else 0)
    if a[:1] in (["hashes"], ["table"]):
        opts = {x.split("=", 1)[0]: x.split("=", 1)[1] for x in a[1:] if x.startswith("--") and "=" in x}
        folders = [x for x in a[1:] if not x.startswith("--")]
        if a[0] == "hashes":
            for f, sid, h in hashes(folders[0], stages_of(opts["--stage"]), only_of(opts)):
                print(f"{h}  {f}  {sid}")
            sys.exit(0)
        txt, bad = table(folders, stages_of(opts["--stage"]), only_of(opts))
        print(txt)
        sys.exit(1 if bad else 0)
    print(__doc__)
