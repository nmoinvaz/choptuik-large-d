#!/usr/bin/env python3
"""The course of the field at the center between two reversals, every stored state of solutions 2 to 11 at D 3.2 to 20
(notes/CENTER_COURSE_DATA.md, #1326).

At the center F = sqrt2 |d phi/d ln T| (T the proper time left) and f = sqrt2 phi. A reversal is a zero of F; of several in a
half period the one with the largest |f| is taken. The share x is (time -ln T since the reversal)/(half a period h), and f is
signed to run from -A to +A. The states and how each gives F are solver/newmath/center_size.py's kinds: flow (flow_period),
rt (solver/rt), series and log (the two polar programs).

Run from the repository's root as `python3 solver/newmath/center_course_table.py CMD`. check exits 1 on a miss.

  table --raw=DIR --raw2=DIR --raw3=DIR --bin=flow_period
            writes center_course_table.csv: one row per (solution, D, program), and one more, never used, for each
            state of KEPT. rate_NNN and field_NNN are F and f at share 0.NNN,
            after_NNN and before_NNN are F at time N.NN after the reversal and before the next one (empty beyond h).
            F_least and share_least are the least |F| between the first and the last peak of |F| in a half period and
            its share (center_rate.py's least rate), empty where |F| has one peak only
            line_slope, line_start and line_miss are the straight line in artanh(1/F) from share 0.15 to 0.60; miss_* are
            the largest misses, carried back to F, of lines in artanh(1/F), 1/F, ln(F - 1), F^2 and 1/F^2 there
            A flow state is looked for in every .txt whose name carries a solved D, and taken only when a log of its
            folder, or of a folder with "flow" in its name, shows it solved to RESID (a point with no log line and no other
            state has up to 3 states measured by `flow_period drift` instead)
            DIR is a clone of choptuik-large-d-raw, -raw2, -raw3; states are read with git at the commits in REPOS and
            LATER, and missing blobs are fetched in one request
  cover     the solved points without a stored state, and those with weak states only
  lines     per D and solution the line in artanh(1/F): slope, start, largest miss
  rivals    the five quantities at D 3.5, 4, 4.5, 5, 6, 8
  one [--window=lo:hi]
            the difference in F between solutions k and k+1 at every D, shares 0.15 to 0.85 or lo to hi
  limits [--mutate=planted]
            the line's slope against the solution's number and its limit by three forms; planted data first
  ends      near the reversals: agreement at the same time from the reversal against agreement at the same share
  plot [--check]
            center_course_table.svg; --check exits 1 when the file differs from what the table gives
  check --raw=DIR --raw2=DIR --raw3=DIR --bin=flow_period [--mutate=share|swap|field|unsolved|least|coarse]
            the rows against rest_shape.csv and rest_least.csv, two programs at one point, A against center_size.csv, a
            logged solve for every flow state, and F_least of a used row within 1 % of the straight line through the used
            rows of its solution on both sides, each within 1 in D. share: compare 0.025 later; swap: two solutions trade
            places in one program; field: f of one state 1e-3 too large; unsolved: one unsolved state among them; least:
            F_least 2e-3 too large in the used rows; coarse: the state of KEPT is the used row of its point

The commands after table use sound states only (center_size.weak); the CSV holds the weak ones too.

Needs numpy, scipy. At most three flow_period runs at a time.
"""
import csv
import gzip
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.optimize import brentq, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "solver", "rt"))
import center_size as cs  # noqa: E402

CSV = os.path.join(HERE, "center_course_table.csv")
SVG = os.path.join(HERE, "center_course_table.svg")
ARGS, KW, MUT = cs.ARGS, cs.KW, cs.MUT
REPOS = {"raw": "c88f06e8eb93dc12ef5aab2cfea3f2627ac030b8", "raw2": "3f6dbc49c104512a1f60ff39b3b5ac4974675498",
         "raw3": "f8dbdfb6593c0224439170a45ebd06e96ffadda8"}
# folders added to a repository after its commit above, each read at its own commit
LATER = {"raw3": {"I1326-rpi5-leastrate": "ae0373777709dbe52acc7bae38fe952e1bc5f1fe"}}
# states listed beside a finer one of the same point and program: solution 2 at D 8.5 on a grid of n0 = 14
KEPT = ("raw2:I1326-rand4-win2/search/walk_12/s2_8.5.txt",)
SINCE = "0ac7889e"  # the commit of raw2 that center_size.csv was read at; later state files are looked at here
CS_AT = dict(cs.REPOS)  # the commits center_size.csv was read at
cs.REPOS.update(REPOS)
SHARES = [(50 + 25 * i) / 1000 for i in range(37)]
TIMES = [i / 10 for i in range(1, 41)]
NAMES = ([f"rate_{round(1000 * x):03d}" for x in SHARES] + [f"field_{round(1000 * x):03d}" for x in SHARES]
         + [f"after_{round(100 * t):03d}" for t in TIMES] + [f"before_{round(100 * t):03d}" for t in TIMES])
LINE = [x for x in SHARES if 0.149 < x < 0.601]
# name: (y of F, F of y, F has to exceed this)
QUANTITIES = {"artanh(1/F)": (lambda F: np.arctanh(1 / F), lambda y: 1 / np.tanh(y), 1), "1/F": (lambda F: 1 / F, lambda y: 1 / y, 0),
              "ln(F-1)": (lambda F: np.log(F - 1), lambda y: 1 + np.exp(y), 1), "F^2": (lambda F: F * F, np.sqrt, 0),
              "1/F^2": (lambda F: 1 / F**2, lambda y: 1 / np.sqrt(y), 0)}
MISS = ["miss_artanh", "miss_inv", "miss_log", "miss_sq", "miss_invsq"]
FITS = ["line_slope", "line_start", "line_miss"] + MISS
LEAST = ["F_least", "share_least"]
HEAD = ["solution", "D", "program", "used", "half_period", "A", "zeros", "off", "tail", "miss", "state"]
PROGRAMS = ("flow", "series", "log", "rt")  # the order of preference at one point
LOW_D = ("3.2", "3.22", "3.25", "3.26", "3.2975")  # solved points below the range of center_size.csv
RESID = 1e-10  # a flow state is taken when a log shows a residual below this
SOLUTIONS, RANGE = range(2, 12), (3.2, 20.0)


def straight(rate):
    """the line in artanh(1/F) from share 0.15 to 0.60: slope, start, largest miss; then, for each quantity of QUANTITIES
    fitted by a line over the same shares, the largest miss carried back to F.  Empty where F does not allow the quantity"""
    x = np.array(LINE)
    F = np.asarray(rate)[[SHARES.index(v) for v in LINE]]
    head, miss = ["", "", ""], []
    for name, (y, back, above) in QUANTITIES.items():
        if not np.all(F > above):
            miss.append("")
            continue
        p = np.polyfit(x, y(F), 1)
        with np.errstate(invalid="ignore", divide="ignore"):
            d = np.abs(back(np.polyval(p, x)) - F).max()
        miss.append(float(d) if math.isfinite(d) else "")
        if name == "artanh(1/F)":
            head = [float(p[0]), float(p[1]), float(np.abs(np.polyval(p, x) - y(F)).max())]
    return head + miss


def least(F):
    """the least |F| between the first and the last peak of |F|, and its share, from F over a half period on an even
    grid; empty with fewer than two peaks"""
    G = np.abs(F)
    top = np.nonzero((G[1:-1] > G[:-2]) & (G[1:-1] >= G[2:]))[0] + 1
    if len(top) < 2:
        return ["", ""]
    low = top[0] + int(np.argmin(G[top[0]:top[-1] + 1]))
    return [float(G[low]), low / len(F)]


# a state as the odd harmonics of F over the time tau = -ln T: F = Re sum b_j e^(i (2j+1) pi tau/h)

class Course:
    def __init__(s, h, b):
        keep = np.nonzero(np.abs(b) > 1e-14 * np.abs(b).max())[0]
        s.h, s.b = h, b[:keep[-1] + 1]
        s.f = 2.0 * np.arange(len(s.b)) + 1
        s.nu = s.f * math.pi / h

    def rate(s, tau):
        return (np.exp(1j * np.multiply.outer(tau, s.nu)) @ s.b).real

    def field(s, tau):
        return (np.exp(1j * np.multiply.outer(tau, s.nu)) @ (s.b / (1j * s.nu))).real

    def turned(s):
        """tau of the reversal, the sign that makes f rise from there, and the zeros of F in a half period"""
        t = s.h * np.arange(4097) / 4096
        v = s.rate(t)
        v[-1] = -v[0]
        zeros = [brentq(s.rate, t[i], t[i + 1], xtol=1e-14) for i in np.nonzero(np.signbit(v[:-1]) != np.signbit(v[1:]))[0]]
        t0 = max(zeros, key=lambda z: abs(s.field(z)))
        return t0, -math.copysign(1, s.field(t0)), len(zeros)

    def row(s):
        t0, sign, zeros = s.turned()
        x = np.array(SHARES)
        at = t0 + x * s.h
        after = [sign * s.rate(t0 + t) if t < s.h else "" for t in TIMES]
        before = [sign * s.rate(t0 + s.h - t) if t < s.h else "" for t in TIMES]
        F_least, share_least = least(sign * s.rate(t0 + s.h * np.arange(4000) / 4000))
        return dict(half_period=s.h, A=abs(float(s.field(t0))), zeros=zeros, F_least=F_least, share_least=share_least,
                    values=list(sign * s.rate(at)) + list(sign * s.field(at)) + after + before)

    def tail(s):
        return cs.tail(s.f, s.b / s.f)


def sampled(h, F):
    """a Course from F on an even grid over a whole period 2h"""
    G = np.fft.rfft(F)[1:-1:2] * 2 / len(F)
    return Course(h, G)


def from_polar(D, omega, c):
    """Y = Re sum 2 c e^(i nu theta) at the center, theta = -omega ln T: F = Y/sqrt(2 (D - 2)) up to its sign"""
    return Course(math.pi / omega, 2 * c / math.sqrt(2 * (D - 2)))


def read_series(data, path, D):
    words = cs.unpack_text(data, path).split("\n", 400)
    M, omega = int(words[0].split()[0]), float(words[1])
    y = np.array(words[2:2 + 2 * ((M + 1) // 2)], float)
    return D, from_polar(D, omega, y[0::2] + 1j * y[1::2])


def read_log(data, path):
    import io
    q = np.load(io.BytesIO(data))
    x, M, N, D = q["h"], int(q["M"]), int(q["N"]), float(str(q["D"]))
    K = (M + 1) // 2
    y = x[:2 * K * (N + 1)].reshape(2 * K, N + 1)[:, 0]
    return D, from_polar(D, x[-1], (y[0::2] + 1j * y[1::2]) / 2)


def read_flow(data, path):
    D, h, u, F, _ = cs.flow_module().center(cs_temp(data, path))
    return D, sampled(h, F)  # u falls along the grid, so tau = -u rises


def flow_grid(data, path):
    """(n0, nn, nf) from the grid line of a flow state"""
    text = gzip.decompress(data) if path.endswith(".gz") else data
    return tuple(int(v) for v in text[:400].decode().split("\n")[3].split()[:3])


def read_rt(data, path):
    from rt_shoot import fourier, read
    from rt_shoot_check import unpack_z
    head, z = read(cs_temp(data, path, ".rts"))
    if "eps" in head:
        raise ValueError("W variables")
    cen, _, _, mu = unpack_z(head, z)
    d3, d4 = cen[1], cen[2]
    t = 2 * np.pi * np.arange(8192) / 8192
    rate = mu + fourier(d3, t, False) / 2                                    # d zeta/dt, dT = -e^(-zeta) dt
    lam = rate.mean()
    k = np.fft.fftfreq(len(t), 1.0 / len(t))
    P = np.fft.fft(rate - lam)
    P[1:] /= 1j * k[1:]
    P[0] = 0
    per = np.fft.ifft(P).real                                                # zeta = lam t + per
    Te = np.exp(per) * np.fft.ifft(np.fft.fft(np.exp(-per)) / (lam - 1j * k)).real
    F = -fourier(d4, t, True) / 2 * Te
    h = 2 * np.pi * lam
    tau = lam * t + per - np.log(Te)
    assert np.all(np.diff(np.r_[tau, tau[0] + h]) > 0), "time does not rise"
    sp = make_interp_spline(np.r_[tau - h, tau, tau + h], np.r_[-F, F, -F], k=5)
    v = sp(tau[0] + h * np.arange(4096) / 4096)
    return head["D"], sampled(h, np.r_[v, -v])


def cs_temp(data, path, suffix=".txt"):
    """the blob as a file, kept until the process ends"""
    import atexit
    import gzip
    import tempfile
    if path.endswith(".gz"):
        data = gzip.decompress(data)
    fd, name = tempfile.mkstemp(suffix=suffix)
    os.write(fd, data)
    os.close(fd)
    atexit.register(os.remove, name)
    return name


# the states

def git(repo, *a, **kw):
    return subprocess.run(["git", "-C", KW[repo], *a], capture_output=True, text=True, check=True, **kw).stdout


def objects(repo, rev=None):
    """path: blob id at the repository's commit, no symbolic links; without rev, the folders of LATER at theirs"""
    def listed(*which):
        out = git(repo, "-c", "core.quotePath=false", "ls-tree", "-r", "-z", *which)
        return {e.split("\t", 1)[1]: e.split()[2] for e in out.split("\0") if e and not e.startswith("120000")}

    tree = listed(rev or REPOS[repo])
    for folder, at in ({} if rev else LATER.get(repo, {})).items():
        tree.update(listed(at, folder))
    return tree


def blob(repo, path):
    at = LATER.get(repo, {}).get(path.split("/")[0])
    if at is None:
        return cs.blob(repo, path)
    return subprocess.run(["git", "-C", KW[repo], "cat-file", "blob", f"{at}:{path}"], check=True,
                          capture_output=True).stdout


def fetch(repo, oids):
    have = set(git(repo, "cat-file", "--batch-check=%(objectname)", "--batch-all-objects", "--unordered").split())
    want = sorted(set(oids) - have)
    if want:
        print(f"{repo}: fetching {len(want)} files", flush=True)
        git(repo, "-c", "fetch.negotiationAlgorithm=noop", "fetch", "origin", "--no-tags", "--no-write-fetch-head",
            "--recurse-submodules=no", "--filter=blob:none", "--stdin", input="\n".join(want) + "\n")


def named_d(path):
    """the numbers of a state's file name that can be its D: any with a point, and whole ones standing alone"""
    import re
    base = re.sub(r"\.(rts|txt)(\.gz)?$", "", path.split("/")[-1])
    return {round(float(v), 5) for v in re.findall(r"\d+\.\d+|(?<![^_D])\d+(?![^_])", base)}


def candidates(tree):
    """(program, repo, path) of the files that may hold a state the table wants"""
    out = set()

    def named(path, program):
        repo = next((r for r in REPOS if path in tree[r]), None)
        if repo:
            out.add((program, repo, path))

    for r in csv.DictReader(open(os.path.join(HERE, "center_size.csv"))):
        if r["kind"] in PROGRAMS and r["D"] != "inf" and int(r["solution"]) in SOLUTIONS and RANGE[0] <= float(r["D"]) <= RANGE[1]:
            repo, path = r["state"].split(":", 1)
            if path in tree[repo]:
                out.add((r["kind"], repo, path))
    for r in csv.DictReader(open(os.path.join(HERE, "reversal.csv"))):
        if r["kind"] == "rt" and int(r["solution"]) in SOLUTIONS and RANGE[0] <= float(r["D"]) <= RANGE[1]:
            named(r["source"], "rt")
    new = set(git("raw2", "diff", "--name-only", "--diff-filter=AM", SINCE, REPOS["raw2"]).split("\n"))
    wanted = {round(D, 5) for k, D in cs.table() if k in SOLUTIONS and RANGE[0] <= D <= RANGE[1]}
    for repo in REPOS:
        for path in tree[repo]:
            low = path.lower()
            base = low.rsplit("/", 1)[-1]
            if base.startswith(cs.SKIP_NAMES) or any(w in low for w in cs.SKIP_PATHS):
                continue
            rts = base.endswith((".rts", ".rts.gz"))
            later = repo == "raw3" or (repo == "raw2" and path in new)
            if later and rts:
                out.add(("rt", repo, path))
            elif later and path.startswith("I1326-flow") and base.endswith(".txt"):
                out.add(("flow", repo, path))
            elif rts and (named_d(path) & wanted or base.replace(".gz", "")[:-4].split("_")[-1] in LOW_D):
                out.add(("rt", repo, path))
            elif base.endswith((".txt", ".txt.gz")) and not base.startswith("bad") and named_d(path) & wanted:
                out.add(("flow", repo, path))  # period_of drops the files that are no state
    return sorted(out)


def solve_record(states):
    """(D or None, period, residual) of every step of the flow solves logged beside the "repo:path" states or in a
    folder named for the flow solver; a SOLVED line counts as residual 0"""
    import re
    folders = {}
    for state in states:
        repo, path = state.split(":", 1)
        folders.setdefault(repo, set()).add(path.split("/")[0])
    out = []
    for repo in REPOS:
        tree = objects(repo)
        tops = folders.get(repo, set()) | {p.split("/")[0] for p in tree if "flow" in p.split("/")[0]}
        logs = [p for p in tree if p.endswith(".log") and p.split("/")[0] in tops]
        fetch(repo, [tree[p] for p in logs])
        for path in logs:
            text = blob(repo, path).decode(errors="replace")
            out += [(float(D), float(T), 0.0) for D, T in re.findall(r"^SOLVED D (\S+) period (\S+)", text, re.M)]
            steps = re.findall(r"^\s*it \d+ residual .*?-> (\S+) .*?period (\S+)", text, re.M)
            out += [(None, float(T), float(res)) for res, T in steps]
    return out


def best_residual(record, D, period):
    """the lowest residual the logs hold for this state's solve, inf when they hold none"""
    got = [res for d, T, res in record if abs(T / period - 1) < 3e-11 and (d is None or abs(d - D) < 1e-9)]
    return min(got, default=math.inf)


def measured_residual(data, path):
    """the closing residual of a flow state as flow_period's command `drift` measures it"""
    import re
    got = subprocess.run([os.path.abspath(KW["bin"]), "drift", cs_temp(data, path)], capture_output=True, text=True,
                         env=dict(os.environ, RAYON_NUM_THREADS="1"), check=True, timeout=3600)
    return float(re.search(r" residual (\S+)", got.stdout).group(1))


def period_of(program, repo, path):
    """(D, Delta, Course, bytes) of a candidate file, or None when it is no state. A flow state is tracked only if chosen."""
    data = blob(repo, path)
    if program == "flow":
        text = gzip.decompress(data) if path.endswith(".gz") else data
        if not text.startswith(b"flow 1"):
            return None
        head = text[:400].decode().split("\n")
        return float(head[1].split()[0]) + 2, 2 * float(head[2].split()[0]), None, data
    if program == "rt":
        D, course = read_rt(data, path)
    elif program == "log":
        D, course = read_log(data, path)
    else:
        D = cs.read_series(data, path)["D"]
        D, course = read_series(data, path, D)
    return D, 2 * course.h, course, data


def table():
    import re
    tree = {repo: objects(repo) for repo in REPOS}
    files = candidates(tree)
    for repo in REPOS:
        fetch(repo, [tree[repo][p] for _, r, p in files if r == repo])
    rows = cs.table()
    record = solve_record(f"{repo}:{path}" for program, repo, path in files if program == "flow")
    found, skipped, unlogged, kept = {}, {}, {}, []
    for program, repo, path in files:
        try:
            got = period_of(program, repo, path)
        except (Exception, SystemExit) as e:  # rt_shoot.read exits on a state it cannot take
            skipped.setdefault((program, type(e).__name__, str(e)[:60]), []).append(f"{repo}:{path}")
            continue
        if got is None:
            continue
        D, Delta, course, data = got
        if not RANGE[0] - 1e-6 <= D <= RANGE[1] + 1e-6:
            continue
        near = [(abs(Delta / v - 1), k, Dk) for (k, Dk), v in rows.items() if abs(Dk - D) < 2e-6 * D]
        named = re.search(r"/(?:sol|walk)/s(\d+)_\d+(?:\.\d+)?(?:_G\d\w*)?\.txt$", path)
        if near and min(near)[0] <= 2e-4:
            off, k, Dk = min(near)
        elif program == "flow" and named and (int(named.group(1)), round(D, 9)) not in rows:
            off, k, Dk = 0.0, int(named.group(1)), round(D, 9)
        else:
            continue
        if k not in SOLUTIONS:
            continue
        entry = off, repo, path, course, data
        if f"{repo}:{path}" in KEPT:
            kept.append(((k, Dk, program), [entry]))
        elif program == "flow" and (res := best_residual(record, D, Delta)) >= RESID:
            print(f"not shown solved by a log: solution {k} D {D:g}, residual {res:.1e}, {repo}:{path}")
            if res == math.inf:
                unlogged.setdefault((k, Dk), []).append(entry)
        else:
            found.setdefault((k, Dk, program), []).append(entry)
    have = {key[:2] for key in found}
    for (k, D), got in sorted(unlogged.items()):  # no log line and no other state: measure the residual itself
        if (k, D) in have:
            continue
        for entry in sorted(got, key=lambda f: (f[0], f[2]))[:3]:
            res = measured_residual(entry[4], entry[2])
            print(f"measured: solution {k} D {D:g}, residual {res:.1e}, {entry[1]}:{entry[2]}")
            if res < RESID:
                found[k, D, "flow"] = [entry]
                break
    for key, paths in sorted(skipped.items()):
        print(f"skipped {len(paths)} {key}, e.g. {paths[0]}")

    def choose(item):
        (k, D, program), got = item
        best = min(f[0] for f in got)
        got = [f for f in got if f[0] <= max(3e-6, 2 * best)]
        if program == "flow":  # the finest grid, n0 first: it decides the rate most
            got.sort(key=lambda f: (f[0] > cs.OFF, [-n for n in flow_grid(f[4], f[2])], f[0], f[2]))
        elif program == "rt":
            got.sort(key=lambda f: (f[0] > cs.OFF, -len(f[3].b), f[0], f[2]))
        else:
            got.sort(key=lambda f: (f[0] > cs.OFF or f[3].tail() > cs.TAIL, f[3].tail(), f[0], f[2]))
        for off, repo, path, course, data in got:
            try:
                if program == "flow":
                    course = read_flow(data, path)[1]
                miss = cs.rt_miss(data, path) if program == "rt" else ""
                return dict(course.row(), solution=k, D=D, program=program, off=off if (k, D) in rows else "",
                            tail=course.tail(), miss=miss, state=f"{repo}:{path}")
            except Exception as e:
                print("failed", path, type(e).__name__, str(e)[:80])

    cs.flow_module()
    with ThreadPoolExecutor(3) as pool:
        out = [r for r in pool.map(choose, sorted(found.items())) if r]
        aside = [choose(item) for item in kept]
    for r in out:
        r["used"] = 0
    best = {}
    for r in out:
        key = r["solution"], r["D"]
        order = cs.weak(r), PROGRAMS.index(r["program"])
        if key not in best or order < best[key][0]:
            best[key] = order, r
    for _, r in best.values():
        r["used"] = 1
    assert len(aside) == len(KEPT) and all((r["solution"], r["D"]) in best for r in aside), "KEPT: missing or alone"
    out += [dict(r, used=0) for r in aside]
    out.sort(key=lambda r: (r["solution"], r["D"], r["program"], -r["used"]))
    write(out)
    print(f"{len(out)} rows, {len(best)} points, in {os.path.relpath(CSV, ROOT)}")
    return 0


def write(out):
    form = {"D": ".12g", "half_period": ".12g", "A": ".12g", "off": ".1e", "tail": ".1e", "miss": ".1e"}
    with open(CSV, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(HEAD + LEAST + FITS + NAMES)
        for r in out:
            values = ["" if isinstance(v, str) else f"{v:.7g}" for v in r["values"]]
            fits = straight([float(v) for v in values[:len(SHARES)]])  # from the rounded rates, which check reads
            w.writerow([format(r[c], form[c]) if c in form and r[c] != "" else r[c] for c in HEAD]
                       + ["" if r[c] == "" else f"{r[c]:.6g}" for c in LEAST]
                       + ["" if v == "" else f"{v:.6g}" for v in fits] + values)


# what the other commands read

def load():
    """the rows of center_course_table.csv with rate, field, after, before as arrays (nan beyond h)"""
    out = []
    for r in csv.DictReader(open(CSV)):
        got = {c: r[c] for c in HEAD}
        got.update(solution=int(r["solution"]), D=float(r["D"]), used=int(r["used"]), zeros=int(r["zeros"]),
                   half_period=float(r["half_period"]), A=float(r["A"]))
        values = np.array([float(r[c]) if r[c] else math.nan for c in NAMES])
        got.update(rate=values[:37], field=values[37:74], after=values[74:114], before=values[114:])
        got.update({c: float(r[c]) if r[c] else math.nan for c in LEAST + FITS})
        out.append(got)
    return out


# what the table says

SHOWN = (3.5, 4.0, 4.5, 5.0, 6.0, 8.0)
NAME = dict(zip(MISS, QUANTITIES))
WINDOW = (0.15, 0.85)  # shares over which two solutions are held against each other
ONE_CURVE = 0.05       # rest_shape.py's bar for one curve, in F


def points(got, weak=False):
    """D: {solution: the preferred row}; a point with no sound state (center_size.weak) is left out unless weak"""
    out = {}
    for r in got:
        if r["used"] and (weak or not cs.weak(r)):
            out.setdefault(r["D"], {})[r["solution"]] = r
    return out


def cover():
    """which solved points of solutions 2 to 11 have a stored state, and which of those a sound one"""
    got = load()
    solved = {(k, D) for k, D in cs.table() if k in SOLUTIONS and RANGE[0] <= D <= RANGE[1]}
    stored = {(r["solution"], r["D"]) for r in got}
    sound = {(r["solution"], r["D"]) for r in got if r["used"] and not cs.weak(r)}
    print(f"solved points of solutions 2 to 11 at D {RANGE[0]:g} to {RANGE[1]:g} (hp/data/solutions_all_D.csv): {len(solved)}")
    print(f"with a state in the table {len(solved & stored)}, with a sound one {len(solved & sound)}; without a state "
          f"{len(solved - stored)}; points of the table that are not among them {len(stored - solved)}")
    for title, which in (("no state", solved - stored), ("weak states only", stored - sound)):
        print(f"{title}:")
        for k in SOLUTIONS:
            Ds = sorted(D for j, D in which if j == k)
            if Ds:
                print(f"  solution {k}: {len(Ds)} at D " + " ".join(f"{D:g}" for D in Ds))
    return 0


def lines():
    """per D and solution the straight line in artanh(1/F), shares 0.15 to 0.60"""
    print("D        solution  half period    slope    start  largest miss (in artanh)")
    for D, by in sorted(points(load()).items()):
        for k, r in sorted(by.items()):
            text = "F is not above 1 there" if math.isnan(r["line_slope"]) else f"{r['line_slope']:8.4f} {r['line_start']:8.4f}  {r['line_miss']:.4f}"
            print(f"{D:<8g} {k:>3}      {r['half_period']:11.5f}  {text}")
    return 0


def rivals():
    """which of the five quantities is straightest: the median over solutions 3 and up of the largest miss in F"""
    got = points(load())
    print("median over solutions 3 and up of the largest miss in F of a straight line, shares 0.15 to 0.60")
    print("D      states  " + "  ".join(f"{NAME[m]:>12}" for m in MISS) + "   straightest")
    for D in SHOWN:
        rows = [r for k, r in got.get(D, {}).items() if k >= 3]
        med = [float(np.median([math.inf if math.isnan(r[m]) else r[m] for r in rows])) for m in MISS]
        print(f"{D:<6g} {len(rows):>4}    " + "  ".join(f"{v:12.4f}" for v in med) + f"   {NAME[MISS[int(np.argmin(med))]]}")
    wins = {m: 0 for m in MISS}
    rows = [r for by in got.values() for k, r in by.items() if k >= 3]
    for r in rows:
        wins[min(MISS, key=lambda m: math.inf if math.isnan(r[m]) else r[m])] += 1
    print(f"straightest state by state, all {len(rows)} points of solutions 3 and up: "
          + ", ".join(f"{NAME[m]} {wins[m]}" for m in MISS))
    return 0


def apart(a, b, window=WINDOW):
    """the largest difference of F between two rows over the shares of window"""
    x = np.array(SHARES)
    keep = (x >= window[0] - 1e-9) & (x <= window[1] + 1e-9)
    return float(np.abs(a["rate"] - b["rate"])[keep].max())


def one():
    """how far each solution is from the next one, at every D"""
    got = points(load())
    window = tuple(float(v) for v in KW["window"].split(":")) if "window" in KW else WINDOW
    print(f"largest difference in F between solutions k and k+1 over shares {window[0]:g} to {window[1]:g}; "
          f"* is under {ONE_CURVE:g}")
    ks = range(2, 11)
    print("D        " + " ".join(f"{f'{k}-{k + 1}':>7}" for k in ks) + "   one curve from solution")
    for D, by in sorted(got.items()):
        d = {k: apart(by[k], by[k + 1], window) for k in ks if k in by and k + 1 in by}
        if not d:
            continue
        from_k = None
        for k in sorted(d, reverse=True):
            if d[k] >= ONE_CURVE:
                break
            from_k = k
        print(f"{D:<8g} " + " ".join(f"{d[k]:6.3f}{'*' if d[k] < ONE_CURVE else ' '}" if k in d else "      -" for k in ks)
              + f"   {from_k if from_k else 'none'}")
    return 0


# the slope against the solution's number: a + b g(k, q)
def fit_slope(form, k, s):
    """the limit a and the largest residual of the least squares fit"""
    k, s = np.asarray(k, float), np.asarray(s, float)

    def at(g):
        M = np.stack([np.ones_like(k), g], 1)
        c = np.linalg.lstsq(M, s, rcond=None)[0]
        return float(((M @ c - s)**2).sum()), c, float(np.abs(M @ c - s).max())

    if form == "1/k":
        _, c, worst = at(1 / k)
    elif form == "1/k^2":
        _, c, worst = at(1 / k**2)
    else:  # r^k
        grid = np.linspace(0.02, 0.98, 193)
        r = grid[int(np.argmin([at(v**(k - k[0]))[0] for v in grid]))]
        r = minimize_scalar(lambda v: at(v**(k - k[0]))[0], bounds=(max(r - 0.005, 0.001), min(r + 0.005, 0.999)),
                            method="bounded", options={"xatol": 1e-10}).x
        _, c, worst = at(r**(k - k[0]))
    return float(c[0]), worst


FORMS = ("1/k", "1/k^2", "r^k")


def planted_slopes():
    """each form gets its own limit back from data made with it: the largest error"""
    k = np.arange(3.0, 8.0)
    worst = 0
    for form, g in zip(FORMS, (1 / k, 1 / k**2, 0.5**(k - 3))):
        s = -0.4 + 0.3 * g
        if MUT == "planted":
            s[2] += 1e-3
        worst = max(worst, abs(fit_slope(form, k, s)[0] + 0.4))
    return worst


def limits():
    """the slope of the line against the solution's number and its limit, three forms"""
    assert MUT in (None, "planted"), MUT
    worst = planted_slopes()
    print(f"planted data, limit -0.4 from each form: largest error {worst:.1e}")
    if not worst < 1e-6:
        print("FAIL")
        return 1
    print("slope of the line in artanh(1/F) per share; D with at least four solutions from 3 on")
    print("D        solutions  slopes" + " " * 50 + "limit a: " + ", ".join(FORMS) + "   spread   last slope")
    for D, by in sorted(points(load()).items()):
        ks = [k for k in sorted(by) if k >= 3 and not math.isnan(by[k]["line_slope"])]
        if len(ks) < 4:
            continue
        s = [by[k]["line_slope"] for k in ks]
        a = [fit_slope(form, ks, s)[0] for form in FORMS]
        print(f"{D:<8g} {f'{ks[0]}..{ks[-1]}':<9}  {' '.join(f'{v:.4f}' for v in s):<55} "
              + " ".join(f"{v:8.4f}" for v in a) + f"  {max(a) - min(a):7.4f}  {s[-1]:8.4f}")
    return 0


def ends():
    """the parts next to the reversals: do the solutions agree better at the same time from it, or at the same share?"""
    got = points(load())
    x, t = np.array(SHARES), np.array(TIMES)
    print("reference: the highest solution at that D.  The other solutions from 3 on are read at the same time from the")
    print("reversal, then at the same share (that time over the reference's half period); largest difference in F.")
    print("times: 0.1 apart, where the reference's share from the reversal is 0.05 to 0.25")
    print("D        ref others  after: time  share  |  before: time  share")
    for D, by in sorted(got.items()):
        ks = [k for k in sorted(by) if k >= 3]
        if len(ks) < 2:
            continue
        ref = by[ks[-1]]
        out = []
        for part in ("after", "before"):
            keep = (t / ref["half_period"] >= 0.05 - 1e-9) & (t / ref["half_period"] <= 0.25 + 1e-9) & ~np.isnan(ref[part])
            same_t, same_x = [], []
            for k in ks[:-1]:
                r = by[k]
                use = keep & ~np.isnan(r[part]) & (t / ref["half_period"] <= 0.95)
                share = t[use] / ref["half_period"]
                if part == "before":
                    share = 1 - share
                same_t += list(np.abs(r[part][use] - ref[part][use]))
                same_x += list(np.abs(make_interp_spline(x, r["rate"], k=3)(share) - ref[part][use]))
            out.append((max(same_t), max(same_x), int(keep.sum())) if same_t else (math.nan, math.nan, 0))
        print(f"{D:<8g} {ks[-1]:>3} {len(ks) - 1:>5}  {out[0][0]:10.3f} {out[0][1]:6.3f}  |  {out[1][0]:11.3f} {out[1][1]:6.3f}"
              + ("" if min(out[0][2], out[1][2]) >= 3 else "   (few times)"))
    times = (0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0)
    for D in (4.0, 5.0, 6.0):
        by = got.get(D, {})
        ks = [k for k in sorted(by) if k >= 3]
        print(f"D {D:g}: |difference in F| at equal time between solutions k and k+1; last line: largest minus smallest of {ks}")
        print(f"  {'time':<13} " + " ".join(f"{v:6.1f}" for v in times))
        for part in ("after", "before"):
            got_at = {k: np.array([by[k][part][TIMES.index(v)] for v in times]) for k in ks}
            for j, k in zip(ks, ks[1:]):
                print(f"  {part:<7} {f'{j}-{k}':<5} " + " ".join(f"{v:6.3f}" for v in np.abs(got_at[k] - got_at[j])))
            print(f"  {part:<7} range " + " ".join(f"{v:6.3f}" for v in np.ptp(np.array(list(got_at.values())), axis=0)))
    return 0


# the picture

W, H, LEFT = 400, 250, (66, 566)


def colour(k):
    from data_graphs import SERIES
    return SERIES[(k - 2) % len(SERIES)]


def path(svg, pts, color, width=2, dash="", title=""):
    d = "".join(("M" if i == 0 else "L") + f"{x:.1f} {y:.1f}" for i, (x, y) in enumerate(pts))
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    tip = f"<title>{title}</title>" if title else ""
    svg.add(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{extra}>{tip}</path>')


def picture():
    from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, footnote, marker
    got = points(load())
    svg = Svg(1000)
    svg.text(16, 28, "The field's rate at the center between two reversals, F = sqrt2 |d phi / d ln T|, solutions 2 and up", size=15, fill=INK, weight=700)
    svg.text(16, 48, "T: proper time left at the center. Reversal: F = 0. Share: time since the reversal over half a period h.", size=12)
    x = 16
    for k in range(2, 12):
        svg.add(f'<line x1="{x}" y1="68" x2="{x + 20}" y2="68" stroke="{colour(k)}" stroke-width="3"/>')
        svg.text(x + 24, 72, f"{k}", size=12, fill=INK)
        x += 50
    svg.text(x, 72, "= number of the solution (colors of all panels but the last)", size=12)
    top = [120, 120 + H + 90, 120 + 2 * (H + 90), 120 + 3 * (H + 90)]

    def head(i, row, title, sub):
        svg.text(LEFT[i] - 50, top[row] - 24, title, size=13, fill=INK, weight=700)
        svg.text(LEFT[i] - 50, top[row] - 9, sub, size=11)

    for i, D in enumerate((4.0, 8.0)):
        head(i, 0, f"D = {D:g}: against the share", "each line one solution, shares 0.05 to 0.95")
        X, Y = axes(svg, LEFT[i], top[0], W, H, (0, 1), (0, 4), "share of half a period", "rate F", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        for k, r in sorted(got[D].items()):
            path(svg, [(X(v), Y(F)) for v, F in zip(SHARES, r["rate"]) if F <= 4], colour(k), title=f"D {D:g}, solution {k}, half period {r['half_period']:.4f}")
    for i, (part, title, label) in enumerate((("before", "D = 4: against the time BEFORE the next reversal", "ln T left until the reversal"),
                                              ("after", "D = 4: against the time AFTER the reversal", "ln T passed since the reversal"))):
        head(i, 1, title, "the same states; no division by h")
        X, Y = axes(svg, LEFT[i], top[1], W, H, (0, 4), (0, 5), label, "rate F", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        for k, r in sorted(got[4.0].items()):
            pts = [(X(0), Y(0))] + [(X(t), Y(F)) for t, F in zip(TIMES, r[part]) if t < r["half_period"]]
            path(svg, pts, colour(k), title=f"D 4, solution {k}, {part} the reversal")

    head(0, 2, "How far each solution is from the next one", f"largest difference in F over shares {WINDOW[0]:g} to {WINDOW[1]:g}; color: the lower of the two")
    X, Y = axes(svg, LEFT[0], top[2], W, H, (3, 20), (0.01, 1, "log"), "dimension D", "largest difference in F", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    path(svg, [(X(3), Y(ONE_CURVE)), (X(20), Y(ONE_CURVE))], INK_SOFT, 1, "5 4")
    svg.text(X(3) + 6, Y(0.013), f"under the dashed line ({ONE_CURVE:g}): counted as one curve", size=11)
    for k in range(2, 10):
        pts = [(D, apart(by[k], by[k + 1])) for D, by in sorted(got.items()) if k in by and k + 1 in by]
        for D, v in pts:
            marker(svg, "circle", X(D), Y(min(max(v, 0.01), 1)), colour(k), f"D {D:g}, solutions {k} and {k + 1}: {v:.4f}")

    head(1, 2, "Slope of the straight line in artanh(1/F)", "shares 0.15 to 0.60, against 1 / number; positive: F falls")
    X, Y = axes(svg, LEFT[1], top[2], W, H, (0, 0.5), (-0.5, 1.2), "1 / solution number k", "slope per share", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    labels = []
    for D in SHOWN:
        by = got.get(D, {})
        ks = [k for k in sorted(by) if not math.isnan(by[k]["line_slope"]) and -0.5 <= by[k]["line_slope"] <= 1.2]
        if len(ks) < 2:
            continue
        path(svg, [(X(1 / k), Y(by[k]["line_slope"])) for k in ks], INK_SOFT, 1)
        for k in ks:
            marker(svg, "circle", X(1 / k), Y(by[k]["line_slope"]), colour(k), f"D {D:g}, solution {k}: slope {by[k]['line_slope']:.4f}")
        labels.append((Y(by[ks[-1]]["line_slope"]), X(1 / ks[-1]), f"D {D:g}"))
    y = 0
    for at, x, name in sorted(labels):
        y = max(at, y + 12)  # labels at least a line apart
        svg.line(x - 6, at, x - 34, y, INK_SOFT)
        svg.text(x - 36, y + 4, name, size=11, fill=INK, anchor="end")

    head(0, 3, "Which quantity is straightest over shares 0.15 to 0.60", "largest miss in F of a straight line, median over the solutions "
         "3 and up stored at that D (lower is straighter)")
    X, Y = axes(svg, LEFT[0], top[3], 900, H, (0, len(SHOWN)), (0.02, 1, "log"), "dimension D", "largest miss in F",
                xfmt=lambda v: "", yfmt=lambda v: f"{v:g}")
    x = LEFT[0] + 150
    shapes = ("circle", "square", "diamond", "triangle", "cross")
    inks = (SERIES[0], SERIES[1], SERIES[2], SERIES[6], SERIES[9])
    for i, D in enumerate(SHOWN):
        by = [r for k, r in got.get(D, {}).items() if k >= 3]
        svg.text(X(i + 0.5), top[3] + H + 15, f"{D:g} ({len(by)} solutions)", size=11, anchor="middle")
        for j, (m, shape, ink) in enumerate(zip(MISS, shapes, inks)):
            v = float(np.median([math.inf if math.isnan(r[m]) else r[m] for r in by]))
            if math.isfinite(v):
                marker(svg, shape, X(i + 0.3 + 0.1 * j), Y(min(max(v, 0.02), 1)), ink, f"{NAME[m]}, D {D:g}: {v:.4f}")
    for m, shape, ink in zip(MISS, shapes, inks):
        marker(svg, shape, x, top[3] + 14, ink, NAME[m])
        svg.text(x + 10, top[3] + 18, NAME[m], size=12, fill=INK)
        x += 120
    return svg.finish(footnote(svg, ["solver/newmath/center_course_table.csv, #1326"], None, ["numerical evidence"], top[3] + H + 48,
                               "https://github.com/nmoinvaz/choptuik-large-d"))


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    text = picture()
    if "check" in KW:
        same = os.path.exists(SVG) and open(SVG).read() == text
        print("center_course_table.svg matches the table" if same else "center_course_table.svg is out of date")
        return 0 if same else 1
    open(SVG, "w").write(text)
    print("wrote", os.path.relpath(SVG, ROOT))
    return 0


# checks

# two programs: the largest difference of F at the 37 shares, as a share of F, between two states neither of which is weak
BAR_PROGRAMS, BAR_REST, BAR_SIZE = 1e-3, 1e-3, 1e-6
BAR_LEAST, BAR_PLACE = 1e-3, 0.005  # F_least relative, its share absolute (a flat bottom)
BAR_NEIGHBOR, NEAR = 0.01, 1.0  # F_least against the line through its neighbors, at most NEAR away in D
GRID_REST = 1 / 8192  # rest_shape.py takes the reversal at a point of its grid, this far apart in the share


def check():
    assert MUT in (None, "share", "swap", "field", "unsolved", "least", "coarse"), MUT
    got = load()
    if MUT == "coarse":
        kept = [r for r in got if r["state"] in KEPT]
        for r in got:
            if any((r["solution"], r["D"], r["program"]) == (a["solution"], a["D"], a["program"]) for a in kept):
                r["used"] = int(r in kept)
        print("mutation: the state of KEPT is the used row of its point")
    if MUT == "swap":
        # the first D where two solutions each have a sound rt state and a sound state of another program
        sound = {(r["D"], r["solution"], r["program"]) for r in got if not cs.weak(r)}
        both = sorted((D, k) for D, k, program in sound if program == "rt" and any((D, k, p) in sound for p in PROGRAMS[:-1]))
        D, j, k = next((D, j, k) for (D, j), (E, k) in zip(both, both[1:]) if D == E)
        a, b = [r for r in got if r["program"] == "rt" and r["D"] == D and r["solution"] in (j, k)]
        print(f"mutation: solutions {j} and {k} trade places among the rt states at D {D:g}")
        a["solution"], b["solution"] = b["solution"], a["solution"]
        a["used"], b["used"] = b["used"], a["used"]
    if MUT == "field":
        r = next(r for r in got if r["D"] == 4 and r["solution"] == 5 and r["program"] == "flow")
        r["A"] *= 1.001
    fails = 0

    def verdict(ok, text):
        nonlocal fails
        fails += not ok
        print(("ok   " if ok else "FAIL ") + text)

    used = {(r["solution"], r["D"]): r for r in got if r["used"]}
    if MUT == "least":
        for r in used.values():
            r["F_least"] *= 1.002
    old = {}
    for r in csv.DictReader(open(os.path.join(HERE, "rest_shape.csv"))):
        old.setdefault((int(r["solution"]), float(r["D"])), []).append((float(r["share"]), float(r["rate"]), float(r["half_period"])))
    worst, where, raw, count = 0, None, 0, 0
    for key, points in sorted(old.items()):
        r = used.get(key)
        if not r or abs(r["half_period"] / points[0][2] - 1) > 1e-5:
            continue
        count += 1
        x, F = np.array([[p[0], p[1]] for p in points]).T
        curve = make_interp_spline(SHARES, r["rate"], k=5)
        at = x + (0.025 if MUT == "share" else 0)
        off, slope = F - curve(at), curve(at, 1)
        shift = np.clip(off @ slope / (slope @ slope), -GRID_REST, GRID_REST)  # one move of the reversal for the curve
        raw = max(raw, float(np.max(np.abs(off) / F)))
        left = np.abs(off - shift * slope) / F
        if left.max() > worst:
            worst, where = float(left.max()), (key, float(x[left.argmax()]))
    verdict(count >= 10 and worst < BAR_REST, f"rest_shape.csv at {count} points, 19 shares: largest difference {raw:.1e}, and "
            f"{worst:.1e} at {where} with its reversal moved by at most one step of its grid (bar {BAR_REST:g})")

    worst, where, count = 0, None, 0
    for r in csv.DictReader(open(os.path.join(HERE, "rest_least.csv"))):
        mine = used.get((int(r["solution"]), float(r["D"])))
        if not mine or abs(mine["half_period"] / float(r["half_period"]) - 1) > 1e-5:
            continue
        count += 1
        d = max(abs(mine["F_least"] / float(r["least_rate"]) - 1) / BAR_LEAST, abs(mine["share_least"] - float(r["share"])) / BAR_PLACE)
        if not d <= worst:
            worst, where = d, (mine["solution"], mine["D"])
    verdict(count >= 10 and worst < 1, f"F_least and its share against rest_least.csv at {count} points: the worst, at {where}, "
            f"is {worst:.2g} of the bar ({BAR_LEAST:g} in F, {BAR_PLACE:g} in share)")

    lines = {}
    for (k, D), r in sorted(used.items()):
        if not cs.weak(r) and math.isfinite(r["F_least"]):
            lines.setdefault(k, []).append((D, r["F_least"]))
    gaps = [(abs(F / (Fa + (Fb - Fa) * (D - a) / (b - a)) - 1), (k, D)) for k, line in lines.items()
            for (a, Fa), (D, F), (b, Fb) in zip(line, line[1:], line[2:]) if D - a <= NEAR and b - D <= NEAR]
    worst, where = max(gaps)
    over = sorted((g for g in gaps if not g[0] < BAR_NEIGHBOR), reverse=True)
    verdict(len(gaps) >= 100 and not over, f"F_least against the line through its neighbors in D at {len(gaps)} points: "
            f"largest {worst:.1e} at {where}, over {BAR_NEIGHBOR:g} at {len(over)}"
            + "".join(f"\n       solution {k} D {D:g}: {g:.1e}" for g, (k, D) in over[:8]))

    by = {}
    for r in got:
        by.setdefault((r["solution"], r["D"]), []).append(r)
    pairs = {}
    for key, group in sorted(by.items()):
        group.sort(key=lambda r: PROGRAMS.index(r["program"]))
        for i, a in enumerate(group):
            for b in group[i + 1:]:
                if a["program"] == b["program"]:
                    continue
                d = float(np.max(np.abs(a["rate"] - b["rate"]) / np.abs(a["rate"])))
                pairs.setdefault((a["program"], b["program"]), []).append((d, key, cs.weak(a) or cs.weak(b)))
    for (a, b), found in sorted(pairs.items()):
        sound = [(d, key) for d, key, is_weak in found if not is_weak]
        over = [(d, key) for d, key in sound if not d < BAR_PROGRAMS]
        diffs = [d for d, _, _ in found]
        verdict(not over and np.median(diffs) < BAR_PROGRAMS,
                f"{a} against {b}: {len(found)} points, median {np.median(diffs):.1e}, largest {max(diffs):.1e}; neither weak: "
                f"{len(sound)}, largest {max(sound, default=(math.nan,))[0]:.1e}, over {BAR_PROGRAMS:g} at {len(over)}"
                + "".join(f"\n       solution {k} D {D:g}: {d:.1e}" for d, (k, D) in sorted(over, reverse=True)[:8]))

    apart = [(abs(a["F_least"] / b["F_least"] - 1), key) for key, group in by.items() for i, a in enumerate(group)
             for b in group[i + 1:] if a["program"] != b["program"] and not (cs.weak(a) or cs.weak(b))
             and a["F_least"] + b["F_least"] > 0]
    worst, where = max(apart)
    verdict(len(apart) >= 100 and worst < BAR_LEAST, f"F_least between two programs at one point: {len(apart)} pairs, "
            f"neither weak, largest {worst:.1e} at {where} (bar {BAR_LEAST:g})")

    size = {(int(r["solution"]), float(r["D"]), r["kind"]): r for r in csv.DictReader(open(os.path.join(HERE, "center_size.csv")))
            if r["D"] != "inf"}
    now, then = {repo: objects(repo) for repo in REPOS}, {repo: objects(repo, CS_AT.get(repo)) for repo in CS_AT}
    diffs, replaced = [], []
    for r in got:
        key = (r["solution"], r["D"], r["program"])
        if key in size and size[key]["state"] == r["state"]:
            repo, path = r["state"].split(":", 1)
            d = (abs(r["A"] / float(size[key]["A"]) - 1), key)
            (diffs if now[repo].get(path) == then.get(repo, {}).get(path) else replaced).append(d)
    worst, where = max(diffs)
    verdict(len(diffs) >= 200 and worst < BAR_SIZE,
            f"A against center_size.csv on {len(diffs)} states it shares: largest difference {worst:.1e} at {where} (bar {BAR_SIZE:g})")
    for d, (k, D, program) in sorted(replaced, reverse=True):
        print(f"     state file rewritten since center_size.csv: solution {k} D {D:g} ({program}), A differs by {d:.1e}")

    flows = [(r["D"], 2 * r["half_period"], r["state"]) for r in got if r["program"] == "flow"]
    if MUT == "unsolved":  # one with an unsolved log, one with no log
        flows.append((5.75, 13.2763019339693155743, "raw2:I1326-flow6-mm5/walk/s6_5.75.txt"))
        flows.append((8.25, 3.6779415457767391546, "raw2:I1326-rand4-win2/search/walk_12/s2_8.25.txt"))
    record = solve_record(state for _, _, state in flows)
    bad, measured = [], 0
    for D, T, state in flows:
        res = best_residual(record, D, T)
        if res == math.inf:
            repo, path = state.split(":", 1)
            res, measured = measured_residual(blob(repo, path), path), measured + 1
        if res >= RESID:
            bad.append((state, res))
    verdict(len(record) > 1000 and not bad, f"{len(flows)} flow states against {len(record)} logged solve steps, "
            f"{measured} with no log measured here: {len(bad)} not shown to reach {RESID:g}")
    for state, res in bad:
        print(f"     {state}: best residual {res:.1e}")
    print("PASS" if not fails else "FAIL")
    return 1 if fails else 0


def main():
    cmd = ARGS[0] if ARGS else "check"
    return {"table": table, "check": check, "cover": cover, "lines": lines, "rivals": rivals, "one": one, "limits": limits, "ends": ends, "plot": plot}[cmd]()


if __name__ == "__main__":
    sys.exit(main())
