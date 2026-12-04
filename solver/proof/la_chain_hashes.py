"""la_chain_hashes.py [--only=A,B,..] [--procs=N] [--la=flint|numpy] [--timeout=S] [--keep=DIR] [--list] [--control]

Platform check for the routed ball transcendentals (#1164). Runs the seven chains A..G (24 commands) of the routed scripts
in `la` flint mode, each chain in its own scratch copy of solver/ (the stored files are never touched), and prints one
SHA-256 per output: the stdout of each command and every file it writes. Lines that start with # are not compared:

    python3 la_chain_hashes.py --procs=4 > hashes_<machine>.txt
    diff <(grep -v '^#' hashes_<machine>.txt) <(grep -v '^#' hashes_dh170.txt)

Timings are removed before hashing: JSON keys containing "time", "sec", "seconds", "wall" or "elapsed", and `N s` and
`[N s]` in text lines. A JSON file is hashed as sorted-key JSON of its parsed leaves (floats by repr), a stdout or log
line that starts with { likewise. Each file line ends with `=stored` or `!=stored` (the same normalized hash as the file of
that name in the repository, if it has one). Command C.1 (b8_bounds.py) exits 1 with a ValueError on every platform and
on main; its rc is part of the line.

--control checks that this script can fail: five fast commands run in numpy mode and flint mode, each with and without
DETLA_LA_PERTURB_BALL=N (which moves numpy-mode ball midpoints by 2^-N and is ignored by flint mode). The hashes must
change in numpy mode and stay equal in flint mode; the exit status is 1 otherwise.

Needs about 400 MB of scratch space under --keep (default: a temporary directory removed at the end). A chain takes from
seconds to 15 minutes on a 2023 x86 core (G, `route3_bound.py --check`, is the longest); --procs 1 runs them in turn.
"""
import hashlib, json, os, platform, re, shutil, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
SOLVER = os.path.dirname(HERE)
TIMING_KEYS = ("time", "sec", "seconds", "wall", "elapsed")
SECONDS = re.compile(r"\[?\b\d+(\.\d+)? ?s\]?")

CHAINS = {
    "A": [("1", "b5_label.py --json=b5_label.json"), ("2", "b5_label.py check"),
          ("3", "b5_jump.py --json=b5_jump.json"),
          ("4", "b5_jump.py --h8log=b8m_h8_K4_L73.89_d0_1e7.log --json=b5_jump_d0_1e7.json"),
          ("5", "b5_jump.py --h8log=b8m_h8_K4_L73.89_d0_1e6.log --json=b5_jump_d0_1e6.json")],
    "B": [("1", "b7_adjoint.py point --out=b7_box_point.json"),
          ("2", "b7_adjoint.py adjoint --box=b7_box_point.json --out=b7_adjoint_point.json"),
          ("3", "b7_ift.py --adj=b7_adjoint.json --jump=b5_jump_d0_1e7.json --json=b7_ift.json"),
          ("4", "b7_ift.py --adj=b7_adjoint.json --jump=b5_jump_d0_1e6.json"),
          ("5", "b7_ift.py --adj=b7_adjoint.json --jump=b5_jump.json")],
    "C": [("1", "b8_bounds.py 4 73.89"), ("2", "b8m_bounds.py 4 73.89"),
          ("3", "b5_bounds.py --kappa=0.3 --Z=0.0085 --json=b5_bounds_k0.3_Z0.0085.json"),
          ("4", "b8m_h8.py 4 73.89 --log=b8m_scan_K4_box.log --rA=2e-6 --rW=2e-6")],
    "D": [("1", "b8m_lc.py 4 73.89 --rA=2e-6 --rW=2e-6 --lip")],
    "E": [("1", "entire_cert_rig.py planted"), ("2", "entire_cert_omega.py planted"), ("3", "entire_cert_omega.py real")],
    "F": [("1", "route3_head.py --lemmas"), ("2", "route3_head.py --check"), ("3", "route3_bound.py --lemmas"),
          ("4", "route3_head.py --scope")],
    "G": [("1", "route3_bound.py --constants"), ("2", "route3_bound.py --check")],
}
# fast commands that reach a routed call, with the N of DETLA_LA_PERTURB_BALL that moves their output
CONTROL = {"A.1": 40, "A.3": 40, "A.4": 40, "C.3": 1, "E.1": 10}


def norm_json(x):
    if isinstance(x, dict):
        return {k: norm_json(v) for k, v in x.items() if not any(t in k.lower() for t in TIMING_KEYS)}
    if isinstance(x, list):
        return [norm_json(v) for v in x]
    return x


def norm_text(s):
    out = []
    for line in s.splitlines():
        if line.startswith("{"):
            try:
                out.append(json.dumps(norm_json(json.loads(line)), sort_keys=True))
                continue
            except ValueError:
                pass
        out.append(SECONDS.sub("", line))
    return "\n".join(out) + "\n"


def digest(path, data=None):
    """hash of the normalized content of a file (or of `data`, a str, for a stdout)"""
    if data is None:
        raw = open(path, "rb").read()
        if path.endswith(".json"):
            try:
                data = json.dumps(norm_json(json.loads(raw)), sort_keys=True)
            except ValueError:
                data = None
        elif path.endswith((".log", ".txt", ".out")):
            data = norm_text(raw.decode("utf-8", "replace"))
        if data is None:
            return hashlib.sha256(raw).hexdigest()
    elif not isinstance(data, str):
        data = data.decode("utf-8", "replace")
    if path is None:
        data = norm_text(data)
    return hashlib.sha256(data.encode("utf-8")).hexdigest()


def snapshot(d):
    out = {}
    for name in os.listdir(d):
        p = os.path.join(d, name)
        if os.path.isfile(p):
            st = os.stat(p)
            out[name] = (st.st_mtime_ns, st.st_size)
    return out


def run_cmds(work, items, env_for, timeout):
    """runs [(id, command)] in turn in a fresh copy of solver/ under work; returns [(id, rc, [(kind, name, hash)])]"""
    shutil.copytree(SOLVER, os.path.join(work, "solver"), ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    proof = os.path.join(work, "solver", "proof")
    res = []
    for i, cmd in items:
        before = snapshot(proof)
        p = subprocess.run([sys.executable] + cmd.split(), cwd=proof, env=env_for(i), capture_output=True, timeout=timeout)
        rows = [("stdout", "", digest(None, p.stdout.decode("utf-8", "replace")))]
        after = snapshot(proof)
        for name in sorted(k for k in after if after[k] != before.get(k)):
            if name.endswith((".json", ".log", ".txt", ".out", ".npz", ".npy")):
                new = os.path.join(proof, name)
                old = os.path.join(HERE, name)
                same = os.path.isfile(old) and digest(old) == digest(new)
                rows.append(("file", name, digest(new) + ("  =stored" if same else "  !=stored")))
        res.append((i, p.returncode, rows))
    return res


def run_chain(ch, root, env, timeout):
    return run_cmds(os.path.join(root, ch), [(f"{ch}.{n}", cmd) for n, cmd in CHAINS[ch]], lambda i: env, timeout)


def make_env(la, perturb=0):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONHASHSEED="0")
    for k in ("DETLA_LA", "DETLA_LA_PERTURB_BALL", "DETLA_LA_PERTURB_QR", "DETLA_LA_OFF"):
        env.pop(k, None)
    env["DETLA_LA"] = la
    if perturb:
        env["DETLA_LA_PERTURB_BALL"] = str(perturb)
    return env


def commit():
    try:
        r = subprocess.run(["git", "rev-parse", "--short=8", "HEAD"], cwd=HERE, capture_output=True, text=True)
        return r.stdout.strip() or "unknown"
    except OSError:
        return "unknown"


def header(la, chains):
    import flint
    print(f"# python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}, la mode {la}, chains {','.join(chains)}; "
          f"machine {platform.machine()}, system {platform.system()}, python {platform.python_version()}, commit {commit()} "
          "(compare the lines that do not start with #)")


def control(root, timeout):
    """each fast command in numpy and flint mode, with and without the planted perturbation"""
    items = [(i, dict((f"{c}.{n}", cmd) for c in CHAINS for n, cmd in CHAINS[c])[i]) for i in CONTROL]
    bad = 0
    for mode in ("numpy", "flint"):
        got = {}
        for tag in ("plain", "perturbed"):
            env_for = lambda i: make_env(mode, CONTROL[i] if tag == "perturbed" else 0)
            got[tag] = {i: rows for i, _, rows in run_cmds(os.path.join(root, f"{mode}_{tag}"), items, env_for, timeout)}
        for i in CONTROL:
            changed = got["plain"][i] != got["perturbed"][i]
            ok = changed if mode == "numpy" else not changed
            bad += not ok
            print(f"control {i} {mode}: DETLA_LA_PERTURB_BALL={CONTROL[i]} {'changes' if changed else 'does not change'} the "
                  f"hashes -> {'ok' if ok else 'FAIL'}")
    print("control:", "all fire" if not bad else f"{bad} FAILED")
    return 1 if bad else 0


def main():
    opts = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    chains = [c for c in opts.get("only", "A,B,C,D,E,F,G").split(",") if c]
    if "list" in opts:
        for c in chains:
            for n, cmd in CHAINS[c]:
                print(f"{c}.{n} {cmd}")
        return 0
    la = opts.get("la", "flint")
    timeout = float(opts.get("timeout", 7200))
    procs = int(opts.get("procs", min(len(chains), os.cpu_count() or 1)))
    keep = opts.get("keep")
    root = os.path.abspath(keep) if keep else tempfile.mkdtemp(prefix="la_chain_hashes_")
    os.makedirs(root, exist_ok=True)
    try:
        if "control" in opts:
            return control(root, timeout)
        header(la, chains)
        sys.stdout.flush()
        t0 = time.time()
        env = make_env(la)
        with ThreadPoolExecutor(max_workers=procs) as ex:
            futs = {c: ex.submit(run_chain, c, root, env, timeout) for c in chains}
            results = [r for c in chains for r in futs[c].result()]
        allhash = hashlib.sha256()
        for i, rc, rows in results:
            for kind, name, h in rows:
                line = f"{i} rc={rc} {kind} {name or '-'} {h}"
                allhash.update(line.encode())
                print(line)
        print(f"ALL {allhash.hexdigest()}")
        print(f"# {time.time() - t0:.0f} s wall, {procs} chains at a time", file=sys.stderr)
    finally:
        if not keep:
            shutil.rmtree(root, ignore_errors=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
