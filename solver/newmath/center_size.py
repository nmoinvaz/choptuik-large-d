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

  read  --raw=DIR --raw2=DIR --bin=flow_period   every state matching a row of hp/data/solutions_all_D.csv, and every flow state
                                                 named s<solution>_<D> at a point the table lacks; writes center_size.csv
  agree --raw=DIR --raw2=DIR --bin=flow_period [--mutate=norm|half|periodic|twice|coarse]
                                                 the same solution and D from two kinds of state agree to 1e-6; each mutation exits 1
  holdout [--mutate=planted]                     five forms for the slope against k, each fitted below the highest slope of every D;
                                                 writes center_size_holdout.csv. Exits 1 without writing when planted data is not
                                                 recovered, which the mutation makes happen
  score                                          the forecasts of center_size_holdout.csv against the slopes of center_size.csv
  count                                          the table's rows and points, its coverage of the solved table, the slopes at D = infinity
  limit [--mutate=swap|shift]                    the five forms' limit a(D) for D 4 to 30, written to center_size_limits.csv; four
                                                 candidates for a(D) against the bound a <= the last slope; the known step 4 w0/n of
                                                 notes/PERIOD_CLOSURE.md at D 6 and 7.  swap reorders two slopes, shift puts
                                                 sqrt(D - 3/2) for sqrt(D - 1) in w0; each exits 1
  plot [--check]                                 center_size.svg: the slope against 1/k with the fitted forms at six D; --check
                                                 exits 1 when the file differs from what the table gives

The slope s_k = (A_k+1 - A_k)/(h_k+1 - h_k) is between solutions k and k+1. At D = infinity it is of A sqrt(D - 2), not of A.

DIR is a clone of choptuik-large-d-raw (--raw) or -raw2 (--raw2); the states are read with `git cat-file` at the commits in REPOS, so
nothing is checked out. flow_period is the binary built in solver/newmath/flow_period. The fits are solved in double-double by
solver/proof/la.py (requirements-dd.txt); the rest is float64. Needs numpy, scipy.
"""
import csv
import functools
import io
import math
import os
import re
import subprocess
import sys
import tarfile
import tempfile
import zlib
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
import la  # noqa: E402
CSV = os.path.join(HERE, "center_size.csv")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
REPOS = {"raw": "c88f06e8e", "raw2": "0ac7889e"}
COLUMNS = ("solution", "D", "kind", "Delta", "h", "A", "A_sqrt_n", "off", "tail", "miss", "second", "states", "state")
KINDS = ("flow", "series", "log", "rt", "limit")  # the order of preference at one point
# a state is weak when its period is this far from the solved table's, its harmonics end this high, or an RT state misses
# the equations its solver does not impose by this much; weak states show errors in A up to 6e-4
OFF, TAIL, MISS = 1e-6, 1e-7, 1e-7
SKIP_NAMES = ("start", "pre", "rough", "suspect")  # unsolved states by their file names
SKIP_PATHS = ("void", "coarse", "probe/", "controls/", "ctl/", "draft")
# states of solution n at D = infinity, the ones behind the periods of the table
LIMIT = ("raw", "I1326-law-mm5/law_states.tar.xz", "cnt2/n{}.txt")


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
    return dict(reading("rt", D, Delta, f, a), M=M)


def rt_miss(data, path):
    """the largest of the two constraint equations the solver does not impose, at the state's nodes"""
    sys.path.insert(0, os.path.join(ROOT, "solver", "rt"))
    from rt_shoot import read as rt_state
    from rt_shoot_check import Eqs, unpack_z
    if path.endswith(".gz"):
        data = zlib.decompress(data, 47)
    with tempfile.NamedTemporaryFile(suffix=".rts") as t:
        t.write(data)
        t.flush()
        head, z = rt_state(t.name)
    _, st, _, mu = unpack_z(head, z)
    q = Eqs(head["D"], mu, head["M"])
    return max(max(q.others(x, st[i].ravel())) for i, x in enumerate(head["nodes"]))


def weak(r):
    return float(r["off"] or 0) > OFF or float(r["tail"]) > TAIL or float(r["miss"] or 0) > MISS


def best(rows=None):
    """the preferred row of each (solution, D) of center_size.csv, with `weak` telling whether it is one"""
    out = {}
    for r in rows or csv.DictReader(open(CSV)):
        key = int(r["solution"]), float(r["D"])
        r = dict(r, weak=weak(r))
        if key not in out or (r["weak"], KINDS.index(r["kind"])) < (out[key]["weak"], KINDS.index(out[key]["kind"])):
            out[key] = r
    return out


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


@functools.lru_cache(maxsize=None)
def flow_module():
    sys.path.insert(0, HERE)
    argv, sys.argv = sys.argv, sys.argv[:1]
    import flow_period
    sys.argv = argv
    flow_period.BIN = os.path.abspath(KW["bin"])
    return flow_period


def read_flow(data, path):
    flow_period = flow_module()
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
            named = re.search(r"/(?:sol|walk)/s(\d+)_\d+(?:\.\d+)?(?:_G\d\w*)?\.txt$", path)
            if near and min(near)[0] <= 2e-4:
                off, k, Dk = min(near)
                assert kind != "flow" or not named or int(named.group(1)) == k, (path, k, Dk)
            elif kind == "flow" and named:
                # a flow state says its own D and h, and its name the solution: it counts where the table has no row
                off, k, Dk = 0.0, int(named.group(1)), round(D, 9)
                if (k, Dk) in rows:
                    print("flow state far from the table's period", path)
                    continue
            else:
                continue
            count[kind] = count.get(kind, 0) + 1
            found.setdefault((k, Dk, kind), []).append((off, None if kind == "flow" else got, repo, path))
    print("matched", count, "unreadable", bad)
    if KW.get("why"):
        for key, paths in sorted(why.items(), key=lambda kv: -len(kv[1]))[:30]:
            print(len(paths), key, paths[:2])
    flows = {}
    for (k, D, kind), files in found.items():
        best = min(f[0] for f in files)
        if kind == "flow":
            # finer grids carry a larger G in the name
            close = [f for f in files if f[0] <= max(3e-6, 2 * best)]
            close.sort(key=lambda f: (f[0], -int((re.findall(r"_G(\d)", f[3]) or ["0"])[-1])))
            flows[k, D] = [(off, repo, path, blob(repo, path)) for off, _, repo, path in close[:3]]

    def track(job):
        off, repo, path, data = job
        try:
            return off, read_flow(data, path), repo, path
        except Exception as e:
            print("flow failed", path, type(e).__name__)
            return None

    flow_module()
    with ThreadPoolExecutor(4) as pool:
        tracked = {key: list(pool.map(track, jobs)) for key, jobs in flows.items()}
    out = []
    for (k, D, kind), files in sorted(found.items()):
        best = min(f[0] for f in files)
        files = [f for f in files if f[0] <= max(3e-6, 2 * best)]
        if kind == "flow":
            files = [f for f in tracked[k, D] if f]
            if not files:
                continue
        else:
            if kind == "rt":
                files.sort(key=lambda f: (f[0] > OFF, -f[1]["M"], f[0], f[3]))
            else:
                files.sort(key=lambda f: (f[0] > OFF or f[1]["tail"] > TAIL, f[1]["tail"], f[0], f[3]))
        off, got, repo, path = files[0]
        other = next((f for f in files[1:] if f[1]["tail"] != got["tail"] or f[3] != path), None)
        got = dict(got, solution=k, D=D, off=abs(got["Delta"] / rows[k, D] - 1) if (k, D) in rows else "", miss=rt_miss(blob(repo, path), path) if kind == "rt" else "",
                   states=len(files), state=f"{repo}:{path}",
                   second="" if other is None else abs(other[1]["A_sqrt_n"] / got["A_sqrt_n"] - 1))
        out.append(got)
    repo, archive, member = LIMIT
    with tarfile.open(fileobj=io.BytesIO(blob(repo, archive)), mode="r:xz") as t:
        for k in range(1, 12):
            got = read_limit(t.extractfile(member.format(k)).read(), member.format(k))
            assert abs(got["Delta"] / rows[k, math.inf] - 1) < 1e-9, (k, got["Delta"], rows[k, math.inf])
            out.append(dict(got, solution=k, off=abs(got["Delta"] / rows[k, math.inf] - 1), miss="", states=1, second="",
                            state=f"{repo}:{archive}!{member.format(k)}"))
    out.sort(key=lambda r: (r["solution"], r["D"], r["kind"]))
    form = {"D": ".12g", "Delta": ".12g", "h": ".12g", "A": ".12g", "A_sqrt_n": ".12g", "off": ".1e", "tail": ".1e", "miss": ".1e", "second": ".1e"}
    with open(CSV, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows([format(r[c], form[c]) if c in form and r[c] != "" else r[c] for c in COLUMNS] for r in out)
    print(f"{len(out)} rows in {os.path.relpath(CSV, ROOT)}")
    return 0


# agreement

def agree():
    by = {}
    for r in csv.DictReader(open(CSV)):
        by.setdefault((int(r["solution"]), float(r["D"])), []).append(r)
    A = {}
    for key, group in by.items():
        if len(group) > 1:
            for r in group:
                repo, path = r["state"].split(":", 1)
                A[key, r["kind"]] = READ[r["kind"]](blob(repo, path), path)["A"]
    fails = 0
    pairs = {}
    for (k, D), group in sorted(by.items()):
        group = sorted(group, key=lambda r: KINDS.index(r["kind"]))
        for i, x in enumerate(group):
            for y in group[i + 1:]:
                off = abs(A[(k, D), x["kind"]] / A[(k, D), y["kind"]] - 1)
                pairs.setdefault((x["kind"], y["kind"]), []).append((off, k, D, weak(x) or weak(y)))
    for (a, b), got in sorted(pairs.items()):
        offs = [g[0] for g in got]
        sound = [g[0] for g in got if not g[3]]
        ok = float(np.median(offs)) < 1e-6
        fails += not ok
        print(("PASS " if ok else "FAIL ") + f"{a} against {b}: {len(got)} points, median difference {np.median(offs):.1e}, "
              f"largest {max(offs):.1e}; with neither state weak {len(sound)} points, largest {max(sound, default=math.nan):.1e}, "
              f"over 1e-6 at {sum(o >= 1e-6 for o in sound)}")
    for (a, b), got in sorted(pairs.items()):
        for off, k, D, is_weak in got:
            if off >= 1e-6 and not is_weak:
                print(f"  over 1e-6 with neither weak: solution {k} D {D:g} {a}-{b} {off:.1e}")
    for k, D in ((4, 5.0), (4, 4.0)):
        got = {r["kind"]: A[(k, D), r["kind"]] for r in by.get((k, D), []) if ((k, D), r["kind"]) in A}
        spread = max(got.values()) / min(got.values()) - 1 if len(got) > 1 else math.inf
        fails += not spread < 1e-6
        print(("PASS " if spread < 1e-6 else "FAIL ") + f"solution {k} D {D:g}: "
              + ", ".join(f"{kind} {v:.10f}" for kind, v in sorted(got.items())) + f"; spread {spread:.1e}")
    # only the flow state reaches the bar here, so its value is held to an earlier one
    rows = {r["kind"]: r for r in by[5, 6.0]}
    off = abs(A[(5, 6.0), "flow"] / 3.992101971 - 1)
    fails += not off < 1e-6
    print(("PASS " if off < 1e-6 else "FAIL ") + f"solution 5 D 6: flow {A[(5, 6.0), 'flow']:.10f} against 3.992101971, {off:.1e}")
    print(f"NOT MET solution 5 D 6 from two kinds: rt {A[(5, 6.0), 'rt']:.10f}, {abs(A[(5, 6.0), 'rt'] / A[(5, 6.0), 'flow'] - 1):.1e} "
          f"from flow; that rt state's period is {float(rows['rt']['off']):.1e} from the solved table's")
    return 1 if fails else 0


# the slope against k

HOLDOUT = os.path.join(HERE, "center_size_holdout.csv")
LIMITS = os.path.join(HERE, "center_size_limits.csv")
SVG = os.path.join(HERE, "center_size.svg")
# name: (numbers fitted, the k-dependence g in s = a + b g(k, q), the range searched for q)
FORMS = {"1/k": (2, lambda k, q: 1 / k, None), "1/(k+1/2)": (2, lambda k, q: 1 / (k + 0.5), None),
         "ln k": (2, lambda k, q: np.log(k), None), "k^-q": (3, lambda k, q: k ** -q, (0.05, 8.0)),
         "1/(k+q)": (3, lambda k, q: 1 / (k + q), (-1.9, 30.0))}


def slopes():
    """{D: {k: (s_k, whether a side is weak)}}"""
    rows = best()
    out = {}
    for (k, D), x in rows.items():
        y = rows.get((k + 1, D))
        if y:
            col = "A_sqrt_n" if math.isinf(D) else "A"
            s = (float(y[col]) - float(x[col])) / (float(y["h"]) - float(x["h"]))
            out.setdefault(D, {})[k] = (s, x["weak"] or y["weak"])
    return out


def fit(form, k, s):
    """a, b, q of the least squares fit of s = a + b g(k, q)"""
    _, g, span = FORMS[form]
    k, s = np.asarray(k, float), np.asarray(s, float)

    def at(q):
        M = np.stack([np.ones_like(k), g(k, q)], 1)
        try:
            c = la.lstsq(M, s, cov=False).x
        except la.IllConditioned:  # the two columns coincide at this q
            return math.inf, np.zeros(2)
        return float(((M @ c - s) ** 2).sum()), c

    q = None
    if span:
        grid = np.linspace(*span, 400)
        i = int(np.argmin([at(v)[0] for v in grid]))
        q = minimize_scalar(lambda v: at(v)[0], bounds=(grid[max(i - 1, 0)], grid[min(i + 1, 399)]), method="bounded",
                            options={"xatol": 1e-11}).x
    a, b = at(q)[1]
    return a, b, q


def value(form, a, b, q, k):
    return a + b * FORMS[form][1](float(k), q)


def planted():
    """each form gets back its own numbers from data made with them"""
    worst = 0
    k = np.arange(2.0, 8.0)
    for form, (count, g, span) in FORMS.items():
        q = 1.7 if span else None
        s = 0.7 + 0.2 * g(k, q)
        if MUT == "planted":
            s[1] += 1e-3
        a, b, q2 = fit(form, k[:-1], s[:-1])
        worst = max(worst, abs(a - 0.7), abs(value(form, a, b, q2, k[-1]) - s[-1]))
    return worst


def holdout():
    worst = planted()
    print(f"planted data: largest error {worst:.1e}")
    if not worst < 1e-6:
        return 1
    out = []
    for D, got in sorted(slopes().items()):
        ks = [k for k in sorted(got) if k >= 2 and not got[k][1]]
        for form, (count, _, _) in FORMS.items():
            if len(ks) < count + 1:
                continue
            train = ks[:-1]
            a, b, q = fit(form, train, [got[k][0] for k in train])
            out.append((f"{D:.12g}", form, ks[-1], " ".join(map(str, train)), f"{a:.8g}", f"{b:.8g}",
                        "" if q is None else f"{q:.6g}", f"{value(form, a, b, q, ks[-1]):.8f}"))
    with open(HOLDOUT, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("D", "form", "k", "fitted_to", "a", "b", "q", "forecast"))
        w.writerows(out)
    print(f"{len(out)} forecasts in {os.path.relpath(HOLDOUT, ROOT)}")
    return 0


def score():
    all_ = slopes()
    err = {}
    for r in csv.DictReader(open(HOLDOUT)):
        D, k = float(r["D"]), int(r["k"])
        err.setdefault(D, {})[r["form"]] = float(r["forecast"]) - all_[D][k][0]
        ks = [int(v) for v in r["fitted_to"].split()]
        last = all_[D][ks[-1]][0]
        err[D]["same"] = last - all_[D][k][0]
        if len(ks) > 1:
            err[D]["line"] = last + (last - all_[D][ks[-2]][0]) * (k - ks[-1]) / (ks[-1] - ks[-2]) - all_[D][k][0]
    names = list(FORMS) + ["same", "line"]
    groups = (("D <= 16", lambda D: D <= 16), ("16 < D <= 40", lambda D: 16 < D <= 40), ("40 < D < inf", lambda D: 40 < D < math.inf),
              ("D = inf", math.isinf))
    for title, inside in groups:
        Ds = [D for D in sorted(err) if inside(D)]
        print(f"{title}: forecast minus slope, median and largest size, over the D the form could be fitted at")
        for name in names:
            v = [abs(err[D][name]) for D in Ds if name in err[D]]
            if v:
                print(f"  {name:10s} {len(v):3d} D  median {np.median(v):.1e}  largest {max(v):.1e}")
    print("D       " + " ".join(f"{n:>10s}" for n in names))
    for D in sorted(err):
        print(f"{D:<8g}" + " ".join(f"{err[D][n]:+10.1e}" if n in err[D] else " " * 10 for n in names))
    return 0


def guesses(D):
    """a(D) of the four candidates; None where one does not apply"""
    n = D - 2
    u = brentq(lambda v: v - 1 / math.tanh(v), 1.1, 1.3)  # f = coth f: equal wave sizes at large D
    z2, w0 = u * u - 1, 2 * math.atanh(1 / math.sqrt(n + 1))
    return {"G1": u / 2, "G2": math.sqrt(2 / n),
            "G3": math.sqrt(1 + z2 / ((n / 4 - 2) * w0 * w0)) / 2 if n > 8 else None,
            "G4": math.sqrt(1 + 4 * z2 / (n * w0 * w0)) / 2}


def limit():
    got = slopes()
    if MUT == "swap":
        got[6.0][3], got[6.0][4] = got[6.0][4], got[6.0][3]
    strong = {D: [(k, v[k][0]) for k in sorted(v) if k >= 2 and not v[k][1]] for D, v in sorted(got.items()) if 4 <= D <= 47}
    strong = {D: v for D, v in strong.items() if v}
    falls = [D for D, v in strong.items() if any(b[1] >= a[1] for a, b in zip(v, v[1:]))]
    ok = not falls
    two = [D for D, v in strong.items() if len(v) > 1]
    print(f"{'PASS' if ok else 'FAIL'} the slope falls with k (k >= 2) at every D from {min(two):g} to {max(two):g} with two slopes or more "
          f"({len(two)} values of D)"
          + (f"; not at D {', '.join(f'{D:g}' for D in falls)}" if falls else ""))

    out, spread = [], {}
    for D, v in strong.items():
        for form, (count, _, _) in FORMS.items():
            if D > 30 or len(v) < count + 1:
                continue
            k, s = [x[0] for x in v], [x[1] for x in v]
            a, b, q = fit(form, k, s)
            miss = max(abs(value(form, a, b, q, i) - y) for i, y in v)
            end = None if form == "ln k" else a  # ln k keeps falling: its a is the slope at k = 1
            out.append((f"{D:.12g}", f"{D - 2:.12g}", form, k[0], k[-1], len(k), f"{a:.6f}", f"{b:.6f}",
                        "" if q is None else f"{q:.4f}", "" if end is None else f"{end:.6f}", f"{miss:.2e}"))
            if end is not None:
                spread.setdefault(D, []).append((a, len(k)))
    if not MUT:
        with open(LIMITS, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(("D", "n", "form", "k_from", "k_to", "slopes", "a", "b", "q", "limit", "largest_miss"))
            w.writerows(out)
        print(f"{len(out)} fits in {os.path.relpath(LIMITS, ROOT)}")
    print("the limit a(D) of the four forms that have one, least and largest, where all four could be fitted:")
    for D, v in spread.items():
        if len(v) == len(FORMS) - 1:
            lo, hi = min(x[0] for x in v), max(x[0] for x in v)
            print(f"  D {D:<5g} {v[0][1]} slopes  {lo:.3f} to {hi:.3f}")

    print("candidates against the bound a(D) <= last slope:")
    for name in ("G1", "G2", "G3", "G4"):
        used = [(D, guesses(D)[name], v[-1][1]) for D, v in strong.items() if D <= 30 and guesses(D)[name] is not None]
        bad = [D for D, a, s in used if a > s]
        print(f"  {name}: above the last slope at {len(bad)} of {len(used)} D"
              + (f", D {min(bad):g} to {max(bad):g}" if bad else f"; a from {min(a for _, a, _ in used):.3f} "
                 f"to {max(a for _, a, _ in used):.3f}"))

    law = list(csv.DictReader(open(os.path.join(ROOT, "solver", "inner_conv", "data", "limit_second.csv"))))
    lx = np.log([float(r["x"]) for r in law])
    F = CubicSpline(lx, [float(r["F"]) for r in law])
    G = CubicSpline(lx, [math.log(2 / math.tanh(float(r["b0"]))) for r in law])
    print("slope against the large-D law's slope at the same x = k/n, where the mean x of the two solutions is 0.7 or more:")
    for D in (4.0, 5.0, 6.0, 7.0, 8.0, 8.5):
        line = []
        for k, s in strong[D]:
            if (k + 0.5) / (D - 2) >= 0.7:
                a, b = math.log(k / (D - 2)), math.log((k + 1) / (D - 2))
                y = float((G(b) - G(a)) / (F(b) - F(a)))
                line.append(f"x {(k + 0.5) / (D - 2):.2f}: {s:.4f} against {y:.4f} ({100 * (s / y - 1):+.1f}%)")
        print(f"  D {D:<4g} " + "; ".join(line))

    rows = best()
    h = lambda k, D: float(rows[k, D]["h"])
    print("h of solutions 4 to 6 from solution 3 and equal steps: the step of notes/PERIOD_CLOSURE.md at G1's rate, f = 2 a")
    for D in (4.0, 5.0, 6.0, 7.0):
        n, root = D - 2, math.sqrt(D - (1.5 if MUT == "shift" else 1))
        w0, m2 = 2 * math.atanh(1 / root), 2 - n / 4
        z = math.sqrt(m2 * ((2 * guesses(D)["G1"]) ** 2 - 1))
        step = 4 * w0 / n if z * w0 <= 1 else 2 * math.pi / (n / 2 * (math.sqrt(z * z - 1 / w0 ** 2)
                                                             + (math.pi - math.acos(1 / (w0 * z))) / w0))
        line = []
        for k in (4, 5, 6):
            if (k, D) in rows:
                p = h(3, D) + (k - 3) * step
                line.append(f"{k}: {p:.4f} against {h(k, D):.4f} ({100 * (p / h(k, D) - 1):+.1f}%)")
        ratios = [(h(k + 1, D) - h(k, D)) / step for k in range(2, 11) if (k, D) in rows and (k + 1, D) in rows]
        print(f"  D {D:g}  step {step:.4f}  " + "  ".join(line) + "  solved steps over it: " + " ".join(f"{r:.4f}" for r in ratios))
        if D >= 6:
            near = all(b > a for a, b in zip(ratios, ratios[1:])) and abs(ratios[-1] - 1) < 0.01
            ok &= near
            print(f"{'PASS' if near else 'FAIL'} at D {D:g} the solved step rises to the step above, within 1% at the last one")
    return 0 if ok else 1


def count():
    rows, b = list(csv.DictReader(open(CSV))), best()
    print(f"{len(rows)} rows, {len(b)} points, of which {sum(bool(r['weak']) for r in b.values())} weak")
    for k in range(1, 12):
        Ds = sorted(D for j, D in b if j == k)
        print(f"  solution {k:2d}: {len(Ds):3d} points, D {Ds[0]:g} to {max(D for D in Ds if not math.isinf(D)):g}" + (" and infinity" if math.isinf(Ds[-1]) else ""))
    table = {(int(r["solution"]), float(r["D"])) for r in csv.DictReader(open(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv")))}
    table = {p for p in table if p[0] <= 11 and 3.3 <= p[1] <= 60}
    lack = [k for k, D in table if (k, D) not in b]
    print(f"{len(table)} points of solutions 1 to 11 in hp/data/solutions_all_D.csv from D 3.3 to 60: {len(table) - len(lack)} with a state read, "
          f"{len(lack)} without, {lack.count(1)} of them solution 1")
    print("slope of A sqrt(D - 2) against h at D = infinity: " + " ".join(f"{k}:{v[0]:.3f}" for k, v in sorted(slopes()[math.inf].items())))
    return 0


PANELS = (4.0, 5.0, 6.0, 7.0, 16.0, 20.0)
SERIES_OF = {"1/k": 0, "1/(k+1/2)": 1, "k^-q": 2, "1/(k+q)": 3, "ln k": 6}


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    from data_graphs import INK, INK_SOFT, SERIES, SURFACE, Svg, axes, footnote
    got, u = slopes(), guesses(4.0)["G1"]
    svg = Svg(1000)
    svg.text(16, 28, "Size at the center against half the period: the slope falls with the solution's number, but its limit is not fixed",
             size=15, fill=INK, weight=700)
    svg.text(16, 48, "Dots: solved slopes (A of k+1 minus A of k) / (h of k+1 minus h of k). Curves: forms fitted to the dots of each D. "
             "Squares at 1/k = 0: where each form ends.", size=12, fill=INK_SOFT)
    x = 16
    for form, i in SERIES_OF.items():
        dash = ' stroke-dasharray="6 4"' if form == "ln k" else ""
        svg.add(f'<line x1="{x}" y1="68" x2="{x + 24}" y2="68" stroke="{SERIES[i]}" stroke-width="3"{dash}/>')
        label = "a + b ln k (no limit)" if form == "ln k" else {"1/k": "a + b/k", "1/(k+1/2)": "a + b/(k + 1/2)",
                                                             "k^-q": "a + b k^-q", "1/(k+q)": "a + b/(k + q)"}[form]
        svg.text(x + 30, 72, label, size=12, fill=INK)
        x += 150 if form != "1/(k+q)" else 130
    svg.add(f'<line x1="{x + 20}" y1="68" x2="{x + 44}" y2="68" stroke="{INK_SOFT}" stroke-width="2" stroke-dasharray="2 3"/>')
    svg.text(x + 50, 72, f"large-D limit {u:.4f}", size=12, fill=INK)
    W, H, top, yr = 258, 250, 122, (0.35, 1.05)
    for j, D in enumerate(PANELS):
        left, t = 66 + 316 * (j % 3), top + (H + 82) * (j // 3)
        X, Y = axes(svg, left, t, W, H, (0.0, 0.55), yr, "1 / solution number k", "slope of size against half period",
                    xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        ks = [k for k in sorted(got[D]) if k >= 2 and not got[D][k][1]]
        s = [got[D][k][0] for k in ks]
        svg.add(f'<line x1="{X(0):.1f}" y1="{Y(u):.1f}" x2="{X(0.55):.1f}" y2="{Y(u):.1f}" stroke="{INK_SOFT}" stroke-width="2" stroke-dasharray="2 3"/>')
        ends = []
        for form, i in SERIES_OF.items():
            if len(ks) < FORMS[form][0] + 1:
                continue
            a, b, q = fit(form, ks, s)
            pts = []
            for inv in np.concatenate([np.geomspace(1e-6, 0.02, 60), np.linspace(0.021, 1 / ks[0], 80)]):
                y = value(form, a, b, q, 1 / inv)
                if yr[0] <= y <= yr[1]:
                    pts.append((X(inv), Y(y)))
            end = None if form == "ln k" else a
            if end is not None:
                pts.insert(0, (X(0), Y(a)))
                ends.append(a)
            dash = ' stroke-dasharray="6 4"' if form == "ln k" else ""
            svg.add('<path d="' + "".join(("L" if i2 else "M") + f"{px:.1f} {py:.1f}" for i2, (px, py) in enumerate(pts))
                    + f'" fill="none" stroke="{SERIES[i]}" stroke-width="2"{dash}/>')
            if end is not None:
                svg.add(f'<rect x="{X(0) - 5:.1f}" y="{Y(a) - 5:.1f}" width="10" height="10" fill="{SERIES[i]}" stroke="{SURFACE}">'
                        f'<title>D {D:g}, {form}: limit {a:.4f}</title></rect>')
        for k, y in zip(ks, s):
            svg.add(f'<circle cx="{X(1 / k):.1f}" cy="{Y(y):.1f}" r="5" fill="{INK}" stroke="{SURFACE}" stroke-width="1.4">'
                    f'<title>D {D:g}, solutions {k} and {k + 1}: slope {y:.4f}</title></circle>')
        note = f"limits {min(ends):.2f} to {max(ends):.2f}" + ("" if len(ks) > 3 else " (two forms only)")
        svg.text(left, t - 10, f"D = {D:g}:  {note}", size=13, fill=INK, weight=700)
        print(f"D {D:g}  slopes " + " ".join(f"{k}:{y:.5f}" for k, y in zip(ks, s)) + "  limits " + " ".join(f"{a:.4f}" for a in ends))
    bottom = top + 2 * (H + 82) - 20
    end = footnote(svg, ["solver/newmath/center_size.csv, #1326"], None,
                   ["numerical evidence; every value at 1/k = 0 is an extrapolation"], bottom, "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(end)
    if "check" in KW:
        same = os.path.exists(SVG) and open(SVG).read() == text
        print("center_size.svg matches the table" if same else "center_size.svg is out of date")
        return 0 if same else 1
    open(SVG, "w").write(text)
    return 0


if __name__ == "__main__":
    sys.exit({"read": read, "agree": agree, "holdout": holdout, "score": score, "limit": limit, "plot": plot, "count": count}[ARGS[0]]())
