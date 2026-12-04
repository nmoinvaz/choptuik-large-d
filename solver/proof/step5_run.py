#!/usr/bin/env python3
"""Run a stage of step 5 of #1159 (step5_inventory.py lists the steps).

    python3 step5_run.py STAGE --commit=F --work=DIR --raw=DIR --py=PYTHON [--jobs=4] [--only=id,..] [--with-deps]
                               [--rawrepo=DIR] [--dry-run]       (STAGE: 3, or several as 1,4)
    python3 step5_run.py selftest

--commit  the commit under test; the work copy is `git archive F solver` extracted into DIR, so the checkout is never touched
          and the commands run as written. The outputs of the steps are not in the work copy (they are removed when a step
          starts), so a step that reads an upstream output reads the regenerated one.
--raw     the machine's folder in choptuik-large-d-raw (I1159-<machine>/step5): the outputs of each step are copied there under
          the repository's relative paths, with exits.tsv (id, exit, expected, seconds, start, end), step_logs/<id>.log (the
          command's output) and README.md.
--jobs    processes at once (at most 4 beside other lanes), each at below-normal priority, one BLAS thread.
STEP5_PLANT_ULP=<step id> (test only) moves one float leaf of that step's output by one ulp, for the control of the comparison.
A step whose exit status is not the expected one blocks its dependents; the other steps go on. A step already in exits.tsv with
its expected exit is skipped (a resume), and its outputs are copied back into the work copy if they are missing there. The exit
status is 0 only if every step ran as expected.
"""
import argparse
import concurrent.futures as cf
import datetime
import io
import json
import os
import shlex
import shutil
import subprocess
import sys
import tarfile
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import step5_inventory as INV  # noqa: E402


def utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M:%S")


def repo_root():
    return subprocess.check_output(["git", "-C", HERE, "rev-parse", "--show-toplevel"], text=True).strip()


def git_archive(root, commit, path):
    """`git archive commit path` as tar bytes, with the blobs as committed: core.autocrlf=true, the default of Git for Windows (and of
    the Windows runners of GitHub), would turn every text file into CRLF and change the sha256 of fixed_point_M.py that the boxes and
    the README record"""
    return subprocess.check_output(["git", "-c", "core.autocrlf=false", "-c", "core.eol=lf", "-C", root, "archive", "--format=tar", commit, path])


def make_work(commit, work):
    """the work copy: `git archive commit solver` into work; refuses a directory that holds another commit"""
    root = repo_root()
    full = subprocess.check_output(["git", "-C", root, "rev-parse", commit + "^{commit}"], text=True).strip()
    mark = os.path.join(work, ".step5_commit")
    if os.path.exists(mark):
        have = open(mark).read().strip()
        if have != full:
            raise SystemExit(f"step5_run: {work} holds commit {have}, not {full}")
        return full
    if os.path.exists(work) and os.listdir(work):
        raise SystemExit(f"step5_run: {work} is not empty and has no .step5_commit")
    os.makedirs(work, exist_ok=True)
    data = git_archive(root, full, "solver")
    with tarfile.open(fileobj=io.BytesIO(data)) as t:
        t.extractall(work)
    open(mark, "w").write(full + "\n")
    return full


def read_exits(raw):
    done = {}
    f = os.path.join(raw, "exits.tsv")
    if os.path.exists(f):
        for ln in open(f, encoding="utf-8").read().splitlines()[1:]:
            c = ln.split("\t")
            if len(c) >= 3:
                done[c[0]] = (int(c[1]), None if c[2] == "-" else int(c[2]))
    return done


def ok_exit(code, exp):
    return exp is None or code == exp


def expand(cmd, py, rawrepo, wd):
    """argv of a step: split first, then the tokens, so that a Windows path in {PY} is not mangled by the shell syntax"""
    argv = shlex.split(cmd)
    out = []
    for a in argv:
        a = a.replace("{PY}", py).replace("{RAWREPO}", rawrepo or "")
        while "{PIN:" in a:                                  # the first p_in recorded by a refine run
            i = a.index("{PIN:")
            j = a.index("}", i)
            p = json.load(open(os.path.join(wd, a[i + 5:j]), encoding="utf-8"))["history"][0]["p_in"]
            a = a[:i] + ",".join(p) + a[j + 1:]
        while "{P:" in a:
            i = a.index("{P:")
            j = a.index("}", i)
            p = json.load(open(os.path.join(wd, a[i + 3:j]), encoding="utf-8"))["p"]
            a = a[:i] + ",".join(p) + a[j + 1:]
        out.append(a)
    return out


WALL_CLOCK = {"sec", "sec_per_step", "ray_sec"}      # step5_compare.IGNORE_KEYS: a platform difference there is no difference


def plant_ulp(wd, s):
    """test-only, STEP5_PLANT_ULP=<step id>: the first float leaf of the step's first JSON output that is not a wall-clock key moved up
    by one ulp, before the output is collected. It plants one platform difference of one bit for the control of the cross-platform
    comparison (.github/workflows/bits.yml, #1167: the comparison must fail and name the file). Exits if there is no such leaf."""
    import math

    def walk(x):
        for k, v in (x.items() if isinstance(x, dict) else enumerate(x) if isinstance(x, list) else ()):
            if isinstance(v, float) and k not in WALL_CLOCK:
                x[k] = math.nextafter(v, math.inf)
                return f"{k}: {v!r} -> {x[k]!r}"
            if isinstance(v, (dict, list)):
                r = walk(v)
                if r:
                    return r
        return None

    for o in s["out"]:
        if o.endswith(".json"):
            path = os.path.join(wd, o)
            d = json.load(open(path, encoding="utf-8"))
            moved = walk(d)
            if moved:
                with open(path, "w", encoding="utf-8", newline="\n") as fh:
                    json.dump(d, fh, indent=1)
                print(f"{utc()} {s['id']}: STEP5_PLANT_ULP moved a leaf of {o} by one ulp ({moved})", flush=True)
                return
    raise SystemExit(f"step5_run: STEP5_PLANT_ULP={s['id']}: no float leaf to move in {s['out']}")


def fp_sha(wd):
    f = os.path.join(wd, "fixed_point_M.py")
    return __import__("hashlib").sha256(open(f, "rb").read()).hexdigest()[:16] if os.path.exists(f) else "n/a"


def versions(py):
    code = "import sys, platform, numpy, flint; print(sys.version.split()[0], platform.platform(), 'numpy', numpy.__version__, " \
           "'python-flint', flint.__version__, 'FLINT', flint.__FLINT_VERSION__)"
    return subprocess.check_output([py, "-c", code], text=True).strip()


def run_stage(a):
    wd_root = os.path.abspath(a.work)
    full = make_work(a.commit, wd_root)
    wd = os.path.join(wd_root, "solver", "proof")
    raw = os.path.abspath(a.raw)
    os.makedirs(os.path.join(raw, "step_logs"), exist_ok=True)
    stages = {int(x) for x in str(a.stage).split(",")}
    steps = {s["id"]: s for s in INV.STEPS if s["stage"] in stages}
    if not steps:
        raise SystemExit(f"step5_run: no steps in stage {a.stage}")
    chosen = set(steps) if not a.only else set(a.only.split(","))
    if a.with_deps:
        todo = list(chosen)
        while todo:
            for d in steps[todo.pop()]["after"]:
                if d not in chosen:
                    chosen.add(d)
                    todo.append(d)
    unknown = chosen - set(steps)
    if unknown:
        raise SystemExit(f"step5_run: unknown steps {sorted(unknown)}")
    done = read_exits(raw)
    ok = {i for i, (c, e) in done.items() if i in steps and ok_exit(c, steps[i]["exp"])
          and not (c == 0 and any(not os.path.exists(os.path.join(raw, o)) for o in steps[i]["out"]))}
    for i in ok:                                           # a resume: bring the outputs of finished steps back into the work copy
        for o in steps[i]["out"]:
            src, dst = os.path.join(raw, o), os.path.join(wd, o)
            if os.path.exists(src) and not os.path.exists(dst):
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                shutil.copyfile(src, dst)
    if a.dry_run:
        for i, s in steps.items():
            if i in chosen:
                try:
                    line = " ".join(shlex.quote(x) for x in expand(s["cmd"], a.py, a.rawrepo, wd))
                except (OSError, KeyError, ValueError):       # a {P:file} whose file an earlier step writes
                    line = s["cmd"].replace("{PY}", a.py)
                print(f"[{i}] (cd {wd} && {line})")
        return 0
    readme = os.path.join(raw, "README.md")
    if not os.path.exists(readme):
        with open(readme, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(f"# {os.path.basename(os.path.dirname(raw)) + '/' + os.path.basename(raw)}: step 5 outputs of #1159 (certificate "
                     f"reruns for the cross-platform comparison)\n\nMachine: {os.environ.get('COMPUTERNAME') or os.uname().nodename}. "
                     f"Issue: https://github.com/nmoinvaz/choptuik-large-d/issues/1159\n\nCommit under test: {full} (an archive: "
                     f"`git archive`, so the tree is clean). {versions(a.py)}.\n`fixed_point_M.py` sha256 prefix: {fp_sha(wd)}.\n"
                     f"Run by `step5_run.py`; outputs are under the repository's own relative paths (data/, lemmas_M_runs/, "
                     f"lemma6b1_runs*/, logs/), exits.tsv has every step's exit status, step_logs/ its output.\n")
    lock = threading.Lock()
    exits = os.path.join(raw, "exits.tsv")
    if not os.path.exists(exits):
        with open(exits, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("id\texit\texpected\tseconds\tstart\tend\n")
    results = {}

    def collect(s):
        miss = []
        for o in s["out"]:
            src, dst = os.path.join(wd, o), os.path.join(raw, o)
            if os.path.exists(src):
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                shutil.copyfile(src, dst)
            else:
                miss.append(o)
        return miss

    def run(s):
        for o in s["out"]:                                 # the stored copy of an output must not be read by a later step
            p = os.path.join(wd, o)
            if os.path.exists(p):
                os.remove(p)
        argv = expand(s["cmd"], a.py, a.rawrepo, wd)
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", PYTHONUNBUFFERED="1")
        kw = {}
        if os.name == "nt":
            kw["creationflags"] = 0x4000                   # BELOW_NORMAL_PRIORITY_CLASS
        else:
            argv = ["nice", "-n", "10"] + argv
        t0, s0 = time.time(), utc()
        with open(os.path.join(raw, "step_logs", s["id"] + ".log"), "wb") as lg:
            lg.write((" ".join(shlex.quote(x) for x in argv) + "\n").encode())
            lg.flush()
            code = subprocess.call(argv, cwd=wd, stdout=lg, stderr=subprocess.STDOUT, env=env, **kw)
        if os.environ.get("STEP5_PLANT_ULP") == s["id"] and code == 0:
            plant_ulp(wd, s)
        miss = collect(s)
        sec = time.time() - t0
        with lock:
            with open(exits, "a", encoding="utf-8", newline="\n") as fh:
                fh.write(f"{s['id']}\t{code}\t{'-' if s['exp'] is None else s['exp']}\t{sec:.0f}\t{s0}\t{utc()}\n")
            print(f"{utc()} {s['id']}: exit {code} (expected {'any' if s['exp'] is None else s['exp']}), {sec / 60:.1f} min"
                  + (f", MISSING outputs {miss}" if miss and code == 0 else ""), flush=True)
        return code, miss

    pending = {i for i in chosen if i not in ok}
    running, failed = {}, set()
    with cf.ThreadPoolExecutor(max_workers=a.jobs) as ex:
        while pending or running:
            ready = [i for i in sorted(pending) if all(d in ok for d in steps[i]["after"])]
            for i in ready:
                pending.discard(i)
                running[ex.submit(run, steps[i])] = i
                if len(running) >= a.jobs:
                    break
            if not running:                                 # nothing can start: the rest is blocked by a failed or missing step
                for i in sorted(pending):
                    print(f"{utc()} {i}: BLOCKED (waits for {[d for d in steps[i]['after'] if d not in ok]})", flush=True)
                    failed.add(i)
                break
            fin, _ = cf.wait(list(running), return_when=cf.FIRST_COMPLETED)
            for f in fin:
                i = running.pop(f)
                code, miss = f.result()
                results[i] = (code, miss)
                if ok_exit(code, steps[i]["exp"]) and not (code == 0 and miss):
                    ok.add(i)
                else:
                    failed.add(i)
    print(f"{utc()} stage {a.stage}: {len(ok & chosen)} of {len(chosen)} steps as expected, {len(failed)} not")
    return 0 if not failed else 1


def selftest():
    """the runner on fake steps (stage 99) in a fake work copy: order, collection, a failed step blocks its dependents but not the
    others, an expected failure is a pass, a resume skips finished steps and reruns one whose output is gone, a stored output
    is not visible to the step, and a work copy of another commit is refused"""
    import tempfile
    ok = True

    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'ok  ' if cond else 'FAIL'} {name}")

    full = subprocess.check_output(["git", "-C", repo_root(), "rev-parse", "HEAD"], text=True).strip()
    tmp = tempfile.mkdtemp(prefix="step5_selftest_")
    work, raw = os.path.join(tmp, "work"), os.path.join(tmp, "raw")
    os.makedirs(os.path.join(work, "solver", "proof", "data"))
    open(os.path.join(work, ".step5_commit"), "w").write(full + "\n")
    open(os.path.join(work, "solver", "proof", "data", "planted_stored.json"), "w").write("{}")      # a stored output
    py = sys.executable

    def fake(id, code, exp=0, after=(), out=()):
        INV.STEPS.append(dict(stage=99, id=id, cmd=f'{{PY}} -c "{code}"', exp=exp, est=None, after=list(after), out=list(out), doc="", note=""))

    mk = "import os; os.makedirs('data', exist_ok=True); open('data/%s.json', 'w').write('{}')"
    fake("a", mk % "a", out=["data/a.json"])
    fake("b", "import sys; sys.exit(0 if not __import__('os').path.exists('data/planted_stored.json') else 7)", after=["a"], out=["data/planted_stored.json"])
    fake("c", "import sys; sys.exit(3)", after=["a"])
    fake("d", "pass", after=["c"])
    fake("e", "import sys; sys.exit(1)", exp=1, after=["a"])
    fake("f", "pass", after=["e"])
    args = argparse.Namespace(stage=99, commit=full, work=work, raw=raw, py=py, jobs=2, only=None, with_deps=False, rawrepo=None, dry_run=False)
    try:
        rc = run_stage(args)
        ex = {r.split("\t")[0]: r.split("\t") for r in open(os.path.join(raw, "exits.tsv")).read().splitlines()[1:]}
        check("a failed step (exit 3, 0 expected) makes the stage fail, and blocks its dependent", rc == 1 and "c" in ex and ex["c"][1] == "3" and "d" not in ex)
        check("an expected failure (exit 1, 1 expected) is a pass and its dependent runs", ex.get("e", ["", ""])[1] == "1" and "f" in ex)
        check("a stored output is removed from the work copy when its step starts (step b exits 0 only if it is not there)",
              ex.get("b", ["", ""])[1] == "0" and "b" in ex)
        check("the outputs are collected under their relative paths", os.path.exists(os.path.join(raw, "data", "a.json")))
        check("README.md starts with `# folder: what it holds`", open(os.path.join(raw, "README.md")).readline().startswith("# "))
        n1 = len(ex)
        os.remove(os.path.join(raw, "data", "a.json"))                                    # an output that is gone from raw
        run_stage(args)
        ex2 = [r.split("\t")[0] for r in open(os.path.join(raw, "exits.tsv")).read().splitlines()[1:]]
        check("a resume skips the finished steps and reruns a done step whose output is gone (and what depends on none of the "
              "failures)", ex2.count("a") == 2 and ex2.count("e") == 1 and ex2.count("f") == 1 and len(ex2) > n1)
        args2 = argparse.Namespace(**dict(vars(args), commit="HEAD~1", work=work))
        try:
            run_stage(args2)
            refused = False
        except SystemExit:
            refused = True
        check("control: a work copy that holds another commit is refused", refused)
        import math
        env_crlf = dict(GIT_CONFIG_COUNT="1", GIT_CONFIG_KEY_0="core.autocrlf", GIT_CONFIG_VALUE_0="true")       # a Windows runner's default
        fx = "solver/proof/fixed_point_M.py"
        plain = subprocess.check_output(["git", "-C", repo_root(), "archive", "--format=tar", full, fx], env=dict(os.environ, **env_crlf))
        saved = {k: os.environ.get(k) for k in env_crlf}
        os.environ.update(env_crlf)
        try:
            ours = git_archive(repo_root(), full, fx)
        finally:
            for k, v in saved.items():
                os.environ.pop(k, None) if v is None else os.environ.__setitem__(k, v)

        def has_crlf(tar_bytes):
            with tarfile.open(fileobj=io.BytesIO(tar_bytes)) as t:
                return b"\r\n" in t.extractfile(fx).read()
        check("the work copy's source is the committed bytes even when core.autocrlf=true",
              not has_crlf(ours) and has_crlf(plain))
        pj = os.path.join(tmp, "plant.json")
        json.dump({"sec": 2.5, "a": 1.5, "b": [3, 0.25]}, open(pj, "w"))
        plant_ulp(tmp, dict(id="x", out=["plant.json"]))
        d = json.load(open(pj))
        check("STEP5_PLANT_ULP moves the first float leaf that is not a wall-clock key by one ulp and nothing else",
              d == {"sec": 2.5, "a": math.nextafter(1.5, math.inf), "b": [3, 0.25]} and d["a"] != 1.5)
        json.dump({"sec": 2.5, "n": 3}, open(pj, "w"))
        try:
            plant_ulp(tmp, dict(id="x", out=["plant.json"]))
            refused = False
        except SystemExit:
            refused = True
        check("control: an output without a float leaf is refused, so the planted run cannot be a silent no-op", refused)
    finally:
        INV.STEPS[:] = [s_ for s_ in INV.STEPS if s_["stage"] != 99]
        shutil.rmtree(tmp, ignore_errors=True)
    print("SELFTEST " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


def main():
    if sys.argv[1:2] == ["selftest"]:
        return selftest()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", help="a stage, or several separated by commas")
    ap.add_argument("--commit", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--raw", required=True)
    ap.add_argument("--py", default=sys.executable)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--only")
    ap.add_argument("--with-deps", action="store_true")
    ap.add_argument("--rawrepo")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    if a.jobs > 4:
        raise SystemExit("step5_run: at most 4 processes")
    return run_stage(a)


if __name__ == "__main__":
    sys.exit(main())
