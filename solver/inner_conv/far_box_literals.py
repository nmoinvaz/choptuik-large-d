#!/usr/bin/env python3
"""far_box_literals.py: a guard that the box programs never reach the code that writes e = 1/98 as a literal (#89, proof/A_far_box.md 5.14)

    far_box_literals.py site DIR                  writes DIR/sitecustomize.py
    far_box_literals.py report LOG [--allow=NAME,..]   the calls in LOG that were not allowed; exit 1 when there is one
    far_box_literals.py check [--mutate=noguard]  planted calls are caught, a clean import is not; exit 1 when a check fails

far_weighted_cert.bounds_main and check_main and far_weighted_block_join.quadratic write e = 1/98 (and e1 = 1/97) in their bodies, and nothing in the box code patches them
(far_box_efix.py patches far_weighted_block, far_box_defect.py far_weighted_defect). To show that no box program calls them, run it with

    LITERALS_GUARD=1 LITERALS_LOG=LOG PYTHONPATH=DIR python3 far_box_*.py ...

DIR from `site`. Every python process that starts with that PYTHONPATH (the node job's children too) replaces the three functions by ones that write their call (process, function,
first argument) to LOG and raise; LITERALS_ALLOW=quadratic lets a function run, for a program that calls it on the D 100 centre, whose e is 1/98. Without LITERALS_GUARD the
sitecustomize does nothing. The guard sees calls through the imported modules only: `python far_weighted_cert.py check` runs the file as __main__ and is not seen. Run from solver/inner_conv."""
import os
import subprocess
import sys
import tempfile

KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
WATCHED = (("far_weighted_cert", "bounds_main"), ("far_weighted_cert", "check_main"), ("far_weighted_block_join", "quadratic"))

SITE = '''import os
import sys

HERE_ = %r

if os.environ.get("LITERALS_GUARD") == "1":
    import importlib.abc
    import importlib.util

    class Called(Exception):
        pass

    def trap(mod, name):
        orig = getattr(mod, name); allow = [v for v in os.environ.get("LITERALS_ALLOW", "").split(",") if v]
        def f(*a, **k):
            with open(os.environ["LITERALS_LOG"], "a") as g: g.write(f"{os.getpid()} {os.path.basename(sys.argv[0])} {mod.__name__}.{name} {str(a[0])[:60] if a else ''}\\n")
            if name in allow: return orig(*a, **k)
            raise Called(f"{mod.__name__}.{name} writes e = 1/98 as a literal")
        setattr(mod, name, f)

    _old = sys.argv; sys.argv = _old[:1]; sys.path.append(HERE_)
    try:
        import far_weighted_cert
        trap(far_weighted_cert, "bounds_main"); trap(far_weighted_cert, "check_main")
        with open(os.environ["LITERALS_LOG"] + ".armed", "a") as g: g.write(f"{os.getpid()} {os.path.basename(_old[0]) if _old and _old[0] else '-'}\\n")
    finally: sys.argv = _old

    class Finder(importlib.abc.MetaPathFinder):
        def find_spec(self, name, path, target=None):
            if name != "far_weighted_block_join": return None
            sys.meta_path.remove(self)
            try: spec = importlib.util.find_spec(name)
            finally: sys.meta_path.insert(0, self)
            orig = spec.loader.exec_module
            def exec_module(mod): orig(mod); trap(mod, "quadratic")
            spec.loader.exec_module = exec_module
            return spec

    sys.meta_path.insert(0, Finder())
'''


def write_site(d):
    os.makedirs(d, exist_ok=True); open(os.path.join(d, "sitecustomize.py"), "w").write(SITE % os.path.dirname(os.path.abspath(__file__))); return d


def armed(log):
    """the number of processes the guard was armed in (a guard that failed to import writes nothing, and `report` then fails)"""
    return len(open(log + ".armed").read().splitlines()) if os.path.exists(log + ".armed") else 0


def report(log, allow=()):
    """the lines of LOG whose function is not allowed"""
    lines = [v.split(" ", 3) for v in open(log).read().splitlines() if v.strip()] if os.path.exists(log) else []
    return [v for v in lines if v[2].split(".")[-1] not in allow]


def run(code, site, log, mutate=None):
    env = dict(os.environ, PYTHONPATH=site + os.pathsep + os.environ.get("PYTHONPATH", ""), LITERALS_LOG=log)
    if mutate != "noguard": env["LITERALS_GUARD"] = "1"
    here = os.path.dirname(os.path.abspath(__file__)); r = subprocess.run([sys.executable, "-c", f"import sys; sys.path.insert(0, {here!r}); {code}"], env=env, capture_output=True, text=True, cwd=tempfile.gettempdir())
    return r.returncode, r.stderr.strip().splitlines()[-1:] or r.stdout.strip().splitlines()[-1:]


def check():
    bad = []
    def ok(name, c, v=""):
        print(("ok   " if c else "FAIL ") + name, v, flush=True)
        if not c: bad.append(name)
    d = tempfile.mkdtemp(); site = write_site(os.path.join(d, "site")); log = os.path.join(d, "log"); m = MUTATE
    for name, code in (("far_weighted_cert.bounds_main", "import far_weighted_cert as c; c.bounds_main(None, None, [], 2, [], [], [], {})"), ("far_weighted_cert.check_main", "import far_weighted_cert as c; c.check_main()"),
                       ("far_weighted_block_join.quadratic", "import far_weighted_block_join as b; b.quadratic('c', 45, 0.1, 1e-9)")):
        open(log, "w").close(); rc, tail = run(code, site, log, m); lines = report(log)
        ok(f"a call of {name} raises and is logged", rc != 0 and len(lines) == 1 and lines[0][2] == name, f"rc {rc} logged {len(lines)}")
    open(log, "w").close(); rc, tail = run("import far_weighted_cert, far_weighted_block_join", site, log, m); ok("importing the modules is not a call", rc == 0 and not report(log), f"rc {rc}")
    open(log, "w").close(); rc, tail = run("import far_weighted_block_join as b; assert b.fb is not None; print(b.fb.__name__)", site, log, m)
    ok("the guard leaves far_weighted_block_join's own imports alone", rc == 0, f"rc {rc}")
    open(log, "w").close(); env_allow = os.environ.get("LITERALS_ALLOW"); os.environ["LITERALS_ALLOW"] = "check_main"
    try: rc, tail = run("import far_weighted_cert as c; c.check_main()", site, log, m)
    finally:
        if env_allow is None: os.environ.pop("LITERALS_ALLOW", None)
        else: os.environ["LITERALS_ALLOW"] = env_allow
    ok("an allowed function runs, and is still logged", len(report(log)) == 1 and len(report(log, ("check_main",))) == 0, f"rc {rc}")
    ok("the guard says it is armed, from a directory other than the repository's", armed(log) >= 1 or MUTATE == "noguard", f"{armed(log)} armed")
    print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    cmd = POS[0] if POS else "check"
    if cmd == "check": sys.exit(check())
    if cmd == "site": print(write_site(POS[1])); sys.exit(0)
    if cmd == "report":
        left = report(POS[1], tuple(v for v in KW.get("allow", "").split(",") if v))
        for v in left: print("CALLED:", " ".join(v))
        n = armed(POS[1]); print(f"guard armed in {n} process(es); {len(left)} call(s) of the literal 1/98 functions not allowed"); sys.exit(1 if left or n == 0 else 0)
    print(__doc__); sys.exit(2)
