#!/usr/bin/env python3
"""The size of the field at the center, A = max |sqrt2 phi|, against the half period h (notes/CENTER_SIZE.md, #1326).

phi at the center changes sign after half a period, so it has no free constant. Each kind of stored state gives it as follows, with
n = D - 2, h = Delta/2 and odd harmonics nu of the echo's phase theta = omega ln(proper time at the center), omega = 2 pi/Delta.

  rt      solver/rt's states (.rts): sqrt2 phi = the antiperiodic integral of d4(xi = 0)/2 over the state's own time
  series  solver/inner_conv's states (.txt): Y(0, theta) = 2 Re sum c_nu e^(i nu theta), sqrt2 phi = int Y dtheta / (omega sqrt(2 n))
  log     solver/inner_conv/log_colloc.py's states (.npz): the same with the stored c_nu twice the series' ones
  flow    solver/newmath/flow_period states: F = sqrt2 dphi/dln T from flow_period.py's `center`
  limit   D = infinity (solver/inner_conv/ladder states): A sqrt(n) = max |int Y dtheta| / (omega sqrt2), finite, as h is

Run from the repository's root as `python3 solver/newmath/center_size.py CMD`. Each CMD exits 1 when a bar is missed.

  read  --raw=DIR --raw2=DIR --bin=flow_period   every state matching a row of hp/data/solutions_all_D.csv; writes center_size.csv
  agree --raw=DIR --raw2=DIR --bin=flow_period [--mutate=norm|half|periodic|twice|coarse]
                                                 the same solution and D from two kinds of state agree to 1e-6; each mutation exits 1

DIR is a clone of choptuik-large-d-raw (--raw) or -raw2 (--raw2); the states are read with `git cat-file` at the commits in REPOS, so
nothing is checked out. flow_period is the binary built in solver/newmath/flow_period. Float64. Needs numpy, scipy.
"""
import csv
import io
import math
import os
import re
import subprocess
import sys
import tempfile
import zlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
CSV = os.path.join(HERE, "center_size.csv")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
REPOS = {"raw": "c88f06e8e", "raw2": "ef681506"}
COLUMNS = ("solution", "D", "kind", "Delta", "h", "A", "A_sqrt_n", "tail", "second", "states", "state")
SKIP_NAMES = ("start", "pre", "rough", "suspect")  # unsolved states by their file names
SKIP_PATHS = ("void", "coarse", "probe/", "controls/", "ctl/", "draft")
# states of solution n at D = infinity
LIMIT = {1: "I1326-dseries-dh610/states/n1.txt", **{k: f"I1326-tones-dh170/states/n{k}.txt" for k in range(2, 12)}}


# git

class Blobs:
    def __init__(s, repo):
        s.p = subprocess.Popen(["git", "-C", KW[repo], "cat-file", "--batch"], stdin=subprocess.PIPE, stdout=subprocess.PIPE)
        s.rev = REPOS[repo]

    def get(s, path):
        s.p.stdin.write(f"{s.rev}:{path}\n".encode())
        s.p.stdin.flush()
        head = s.p.stdout.readline().split()
        if head[-1] == b"missing":
            raise KeyError(path)
        data = s.p.stdout.read(int(head[2]) + 1)[:-1]
        return data


_blobs = {}


def blob(repo, path):
    if repo not in _blobs:
        _blobs[repo] = Blobs(repo)
    return _blobs[repo].get(path)


def listing(repo):
    out = subprocess.run(["git", "-C", KW[repo], "ls-tree", "-r", "--name-only", REPOS[repo]], capture_output=True, text=True, check=True).stdout
    return out.split("\n")


# the maximum

def peak(f, a):
    """max |g|, g = Re sum a_k e^(i f_k theta), over theta in [0, 2 pi)"""
    keep = np.abs(a) > 1e-17 * np.abs(a).max()
    f, a = f[keep], a[keep]
    th = 2 * np.pi * np.arange(8192) / 8192
    g = (np.exp(1j * np.outer(th, f)) @ a).real
    t = th[np.abs(g).argmax()]
    for _ in range(0 if MUT == "coarse" else 5):
        e = a * np.exp(1j * f * t)
        t -= (1j * f @ e).real / (-(f * f) @ e).real
    if MUT == "coarse":
        t = th[np.abs(g[::64]).argmax() * 64]
    return abs((a @ np.exp(1j * f * t)).real)


def tail(f, a):
    """the largest of the highest eighth of the harmonics against the largest"""
    m = np.abs(a[np.argsort(np.abs(f))])
    return m[-max(2, len(m) // 8):].max() / m.max()


def reading(kind, D, Delta, f, a):
    n = D - 2
    if not (n > 0 and np.all(np.isfinite(a)) and np.abs(a).max() > 0):
        raise ValueError("no field")
    A = peak(f, a)
    return dict(kind=kind, D=D, Delta=Delta, h=Delta / 2, A="" if math.isinf(D) else A, A_sqrt_n=A if math.isinf(D) else A * math.sqrt(n), tail=tail(f, a))


# the readers

def unpack_text(data, path, limit=1 << 16):
    if path.endswith(".gz"):
        return zlib.decompressobj(47).decompress(data, limit).decode()
    return data[:limit].decode()


def read_rt(data, path):
    if path.endswith(".gz"):
        data = zlib.decompress(data, 47)
    lines = data.decode().split("\n")
    head, i = {}, 1
    assert lines[0] == "rtshoot 1", path
    while not lines[i].startswith("n "):
        w = lines[i].split()
        head[w[0]] = w[1:]
        i += 1
    if "eps" in head:
        raise ValueError("W variables")
    M, count = int(head["M"][0]), int(lines[i].split()[1])
    body = lines[i + 1:i + 1 + count]
    value = lambda rows: np.array([np.frombuffer(bytes.fromhex(r.split()[0]), ">f8")[0] for r in rows])
    D = float(head["D"][0])
    d3, d4, mu = value(body[M:2 * M]), value(body[2 * M:3 * M]), value(body[-1:])[0]
    Delta = 4 * np.pi * mu + 2 * np.pi * d3.mean()
    t = 2 * np.pi * np.arange(M) / M
    G = np.fft.fft(d4 * np.exp(-0.5j * t)) / M
    f = np.fft.fftfreq(M, 1.0 / M) + 0.5
    G, f = G[f > 0], f[f > 0]
    if MUT == "periodic":
        f = f - 0.5
        G, f = G[f > 0], f[f > 0]
    a = G / (1j * f) * (2 if MUT == "half" else 1)
    return reading("rt", D, Delta, f, a)


def harmonics(c, D, omega):
    """f and a of sqrt2 phi from Y = Re sum 2 c_nu e^(i nu theta) (the center value of the series)"""
    f = 2.0 * np.arange(len(c)) + 1
    n = D - 2 + (1 if MUT == "norm" else 0)
    return f, 2 * c / (1j * f * omega * math.sqrt(2 * n))


def read_series(data, path):
    words = unpack_text(data, path).split("\n", 400)
    head = words[0].split()
    if len(head) != 3:
        raise ValueError("not a solved series state")
    M, omega = int(head[0]), float(words[1])
    m = re.search(r"_D(\d+(?:\.\d+)?)(?=[_.])", path)
    y = np.array(words[2:2 + 2 * ((M + 1) // 2)], float)
    D = float(m.group(1))
    return reading("series", D, 2 * np.pi / omega, *harmonics(y[0::2] + 1j * y[1::2], D, omega))


def read_log(data, path):
    q = np.load(io.BytesIO(data))
    x, M, N, D = q["h"], int(q["M"]), int(q["N"]), float(str(q["D"]))
    K = (M + 1) // 2
    assert len(x) > 4 * K * (N + 1), path
    y = x[:2 * K * (N + 1)].reshape(2 * K, N + 1)[:, 0]
    omega = x[-1]
    c = (y[0::2] + 1j * y[1::2]) / (1 if MUT == "twice" else 2)
    return reading("log", D, 2 * np.pi / omega, *harmonics(c, D, omega))


def read_flow(data, path):
    sys.path.insert(0, HERE)
    argv, sys.argv = sys.argv, sys.argv[:1]
    import flow_period
    sys.argv = argv
    flow_period.BIN = os.path.abspath(KW["bin"])
    with tempfile.NamedTemporaryFile(suffix=".txt") as t:
        t.write(data)
        t.flush()
        D, h, u, F, _ = flow_period.center(t.name)
    n = len(F)
    G = np.fft.rfft(F)[1:-1] / n
    f = np.arange(1, len(G) + 1).astype(float)
    return reading("flow", D, 2 * h, f, -(h / np.pi) * 2 * G / (1j * f))


def read_limit(data, path):
    words = data.decode().split()
    M, omega = int(words[0]), float(words[3])
    y = np.array(words[4:4 + 2 * ((M + 1) // 2)], float)
    c = y[0::2] + 1j * y[1::2]
    f = 2.0 * np.arange(len(c)) + 1
    return reading("limit", math.inf, 2 * np.pi / omega, f, 2 * c / (1j * f * omega * math.sqrt(2)))


READ = {"rt": read_rt, "series": read_series, "log": read_log, "flow": read_flow, "limit": read_limit}


# the states

def candidates(repo):
    """(kind, path, D from the name or header) of every file that can be a state"""
    for path in listing(repo):
        low = path.lower()
        if low.rsplit("/", 1)[-1].startswith(SKIP_NAMES) or any(w in low for w in SKIP_PATHS):
            continue
        if re.search(r"\.rts(\.gz)?$", low):
            yield "rt", path
        elif repo == "raw2" and re.match(r"I1326-flow[^/]*/.*\.txt$", path):
            yield "flow", path
        elif re.search(r"_D\d+(\.\d+)?[_.][^/]*\.txt(\.gz)?$|_D\d+\.txt(\.gz)?$", path):
            yield "series", path
        elif low.endswith(".npz") and path.startswith(("I1326-", "I1331-", "I1329-")):
            yield "log", path


def table():
    rows = {}
    for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/solutions_all_D.csv"))):
        D = math.inf if r["D"] == "inf" else float(r["D"])
        if r["best"] == "1" or (int(r["solution"]), D) not in rows:
            rows[int(r["solution"]), D] = float(r["Delta"])
    return rows


def read():
    rows = table()
    found = {}
    count, bad, why = {}, {}, {}
    for repo in REPOS:
        for kind, path in candidates(repo):
            try:
                data = blob(repo, path)
                if kind == "flow" and not data.startswith(b"flow 1"):
                    continue
                if kind == "flow":
                    head = data[:400].decode().split("\n")
                    D, Delta = float(head[1].split()[0]) + 2, 2 * float(head[2].split()[0])
                else:
                    got = READ[kind](data, path)
                    D, Delta = got["D"], got["Delta"]
            except Exception as e:
                bad[kind] = bad.get(kind, 0) + 1
                why.setdefault((kind, type(e).__name__, str(e)[:60]), []).append(f"{repo}:{path}")
                continue
            if not 3.2999 <= D <= 60.0001:
                continue
            near = [(abs(Delta / v - 1), k, Dk) for (k, Dk), v in rows.items() if abs(Dk - D) < 2e-6 * D]
            if not near or min(near)[0] > 2e-4:
                continue
            off, k, Dk = min(near)
            count[kind] = count.get(kind, 0) + 1
            found.setdefault((k, Dk, kind), []).append((off, None if kind == "flow" else got, repo, path))
    print("matched", count, "unreadable", bad)
    if KW.get("why"):
        for key, paths in sorted(why.items(), key=lambda kv: -len(kv[1]))[:30]:
            print(len(paths), key, paths[:2])
    out = []
    for (k, D, kind), files in sorted(found.items()):
        best = min(f[0] for f in files)
        files = [f for f in files if f[0] <= max(3e-6, 2 * best)]
        if kind == "flow":
            # finer grids carry a larger G in the name
            files.sort(key=lambda f: (f[0], -int((re.findall(r"_G(\d)", f[3]) or ["0"])[-1])))
            done = []
            for off, _, repo, path in files[:3]:
                try:
                    done.append((off, read_flow(blob(repo, path), path), repo, path))
                except Exception as e:
                    print("flow failed", path, type(e).__name__)
            files = done
            if not files:
                continue
        else:
            files.sort(key=lambda f: (f[1]["tail"], f[0], f[3]))
        _, got, repo, path = files[0]
        other = next((f for f in files[1:] if f[1]["tail"] != got["tail"] or f[3] != path), None)
        got = dict(got, solution=k, D=D, states=len(files), state=f"{repo}:{path}",
                   second="" if other is None else abs(other[1]["A_sqrt_n"] / got["A_sqrt_n"] - 1))
        out.append(got)
    for k, path in LIMIT.items():
        got = read_limit(blob("raw2", path), path)
        assert abs(got["Delta"] / rows[k, math.inf] - 1) < 1e-5, (k, got["Delta"], rows[k, math.inf])
        out.append(dict(got, solution=k, states=1, second="", state=f"raw2:{path}"))
    out.sort(key=lambda r: (r["solution"], r["D"], r["kind"]))
    form = {"D": ".12g", "Delta": ".12g", "h": ".12g", "A": ".12g", "A_sqrt_n": ".12g", "tail": ".1e", "second": ".1e"}
    with open(CSV, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows([format(r[c], form[c]) if c in form and r[c] != "" else r[c] for c in COLUMNS] for r in out)
    print(f"{len(out)} rows in {os.path.relpath(CSV, ROOT)}")
    return 0


# agreement

def agree():
    rows = list(csv.DictReader(open(CSV)))
    by = {}
    for r in rows:
        by.setdefault((int(r["solution"]), float(r["D"])), []).append(r)
    fails = 0
    pairs, worst = 0, {}
    for (k, D), group in sorted(by.items()):
        if len(group) < 2:
            continue
        got = []
        for r in group:
            repo, path = r["state"].split(":", 1)
            got.append(READ[r["kind"]](blob(repo, path), path))
        for x in got[1:]:
            pairs += 1
            key = "-".join(sorted((got[0]["kind"], x["kind"])))
            off = abs(x["A"] / got[0]["A"] - 1)
            if off > worst.get(key, (0,))[0]:
                worst[key] = (off, k, D)
    for key, (off, k, D) in sorted(worst.items()):
        print(f"largest relative difference of A, {key}: {off:.1e} at solution {k} D {D:g}")
    for k, D, want in ((4, 5.0, None), (4, 4.0, None), (5, 6.0, 3.992101971)):
        got = {}
        for r in by.get((k, D), []):
            repo, path = r["state"].split(":", 1)
            got[r["kind"]] = READ[r["kind"]](blob(repo, path), path)["A"]
        spread = max(got.values()) / min(got.values()) - 1 if got else math.inf
        ok = len(got) >= 2 and spread < 1e-6
        if want is not None:
            ok = ok and min(abs(v / want - 1) for v in got.values()) < 1e-6
        fails += not ok
        print(("PASS " if ok else "FAIL ") + f"solution {k} D {D:g}: " + ", ".join(f"{kind} {v:.10f}" for kind, v in sorted(got.items())) + f"; spread {spread:.1e}")
    # the series and log states against another kind, where one exists
    for a, b in (("rt", "series"), ("log", "series")):
        test = [(k, D, g) for (k, D), g in sorted(by.items()) if {a, b} <= {r["kind"] for r in g}]
        offs = []
        for k, D, g in test:
            got = {}
            for r in g:
                if r["kind"] in (a, b):
                    repo, path = r["state"].split(":", 1)
                    got[r["kind"]] = READ[r["kind"]](blob(repo, path), path)["A"]
            offs.append(abs(got[a] / got[b] - 1))
        ok = bool(offs) and float(np.median(offs)) < 1e-6
        fails += not ok
        print(("PASS " if ok else "FAIL ") + f"{a} against {b}: {len(offs)} points, median difference {np.median(offs) if offs else math.nan:.1e}, largest {max(offs, default=math.nan):.1e}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit({"read": read, "agree": agree}[ARGS[0]]())
