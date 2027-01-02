#!/usr/bin/env python3
"""The course of the field at the center between two reversals, every stored state of solutions 2 to 11 at D 3.2 to 20
(notes/CENTER_COURSE_DATA.md, #1326).

At the center F = sqrt2 |d phi/d ln T| (T the proper time left) and f = sqrt2 phi. A reversal is a zero of F; of several in a
half period the one with the largest |f| is taken. The share x is (time -ln T since the reversal)/(half a period h), and f is
signed to run from -A to +A. The states and how each gives F are solver/newmath/center_size.py's kinds: flow (flow_period),
rt (solver/rt), series and log (the two polar programs).

Run from the repository's root as `python3 solver/newmath/center_course_table.py CMD`. check exits 1 on a miss.

  table --raw=DIR --raw2=DIR --raw3=DIR --bin=flow_period
            writes center_course.csv: one row per (solution, D, program). rate_NNN and field_NNN are F and f at share 0.NNN,
            after_NNN and before_NNN are F at time N.NN after the reversal and before the next one (empty beyond h).
            DIR is a clone of choptuik-large-d-raw, -raw2, -raw3; states are read with git at the commits in REPOS, and
            missing blobs are fetched in one request
  check [--mutate=share|swap|field]
            the rows against rest_shape.csv, two programs at one point, and A against center_size.csv.
            share: compare 0.025 later; swap: two solutions trade places in one program; field: f of one state 1e-3 too large

Needs numpy, scipy. At most three flow_period runs at a time.
"""
import csv
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "solver", "rt"))
import center_size as cs  # noqa: E402

CSV = os.path.join(HERE, "center_course.csv")
ARGS, KW, MUT = cs.ARGS, cs.KW, cs.MUT
REPOS = {"raw": "c88f06e8eb93dc12ef5aab2cfea3f2627ac030b8", "raw2": "3f6dbc49c104512a1f60ff39b3b5ac4974675498",
         "raw3": "f8dbdfb6593c0224439170a45ebd06e96ffadda8"}
SINCE = "0ac7889e"  # the commit of raw2 that center_size.csv was read at; later state files are looked at here
cs.REPOS.update(REPOS)
SHARES = [(50 + 25 * i) / 1000 for i in range(37)]
TIMES = [5 * i / 100 for i in range(1, 41)]
NAMES = ([f"rate_{round(1000 * x):03d}" for x in SHARES] + [f"field_{round(1000 * x):03d}" for x in SHARES]
         + [f"after_{round(100 * t):03d}" for t in TIMES] + [f"before_{round(100 * t):03d}" for t in TIMES])
HEAD = ["solution", "D", "program", "used", "half_period", "A", "zeros", "off", "tail", "miss", "state"]
PROGRAMS = ("flow", "series", "log", "rt")  # the order of preference at one point
LOW_D = ("3.2", "3.22", "3.25", "3.26", "3.2975")  # solved points below the range of center_size.csv
SOLUTIONS, RANGE = range(2, 12), (3.2, 20.0)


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
        return dict(half_period=s.h, A=abs(float(s.field(t0))), zeros=zeros,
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


def objects(repo):
    """path: blob id at the repository's commit"""
    out = git(repo, "-c", "core.quotePath=false", "ls-tree", "-r", "-z", REPOS[repo])
    return {e.split("\t", 1)[1]: e.split()[2] for e in out.split("\0") if e}


def fetch(repo, oids):
    have = set(git(repo, "cat-file", "--batch-check=%(objectname)", "--batch-all-objects", "--unordered").split())
    want = sorted(set(oids) - have)
    if want:
        print(f"{repo}: fetching {len(want)} files", flush=True)
        git(repo, "-c", "fetch.negotiationAlgorithm=noop", "fetch", "origin", "--no-tags", "--no-write-fetch-head",
            "--recurse-submodules=no", "--filter=blob:none", "--stdin", input="\n".join(want) + "\n")


def candidates(tree):
    """(program, repo, path) of the files that may hold a state the table wants"""
    out = set()

    def named(path, program):
        repo = next(r for r in REPOS if path in tree[r])
        out.add((program, repo, path))

    for r in csv.DictReader(open(os.path.join(HERE, "center_size.csv"))):
        if r["kind"] in PROGRAMS and r["D"] != "inf" and int(r["solution"]) in SOLUTIONS and RANGE[0] <= float(r["D"]) <= RANGE[1]:
            repo, path = r["state"].split(":", 1)
            out.add((r["kind"], repo, path))
    for r in csv.DictReader(open(os.path.join(HERE, "reversal.csv"))):
        if r["kind"] == "rt" and int(r["solution"]) in SOLUTIONS and RANGE[0] <= float(r["D"]) <= RANGE[1]:
            named(r["source"], "rt")
    new = set(git("raw2", "diff", "--name-only", "--diff-filter=AM", SINCE, REPOS["raw2"]).split("\n"))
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
            elif rts and base.replace(".gz", "")[:-4].split("_")[-1] in LOW_D:
                out.add(("rt", repo, path))
    return sorted(out)


def period_of(program, repo, path):
    """(D, Delta, Course, bytes) of a candidate file, or None when it is no state. A flow state is tracked only if chosen."""
    data = cs.blob(repo, path)
    if program == "flow":
        if not data.startswith(b"flow 1"):
            return None
        head = data[:400].decode().split("\n")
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
    found, skipped = {}, {}
    for program, repo, path in files:
        try:
            got = period_of(program, repo, path)
        except Exception as e:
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
        if k in SOLUTIONS:
            found.setdefault((k, Dk, program), []).append((off, repo, path, course, data))
    for key, paths in sorted(skipped.items()):
        print(f"skipped {len(paths)} {key}, e.g. {paths[0]}")

    def choose(item):
        (k, D, program), got = item
        best = min(f[0] for f in got)
        got = [f for f in got if f[0] <= max(3e-6, 2 * best)]
        if program == "flow":  # a finer grid carries a larger G in the name
            got.sort(key=lambda f: (f[0], -int((re.findall(r"_G(\d)", f[2]) or ["0"])[-1]), f[2]))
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
    write(out)
    print(f"{len(out)} rows, {len(best)} points, in {os.path.relpath(CSV, ROOT)}")
    return 0


def write(out):
    form = {"D": ".12g", "half_period": ".12g", "A": ".12g", "off": ".1e", "tail": ".1e", "miss": ".1e"}
    with open(CSV, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(HEAD + NAMES)
        for r in out:
            w.writerow([format(r[c], form[c]) if c in form and r[c] != "" else r[c] for c in HEAD]
                       + ["" if isinstance(v, str) else f"{v:.7g}" for v in r["values"]])


# what the other commands read

def load():
    """the rows of center_course.csv with rate, field, after, before as arrays (nan beyond h)"""
    out = []
    for r in csv.DictReader(open(CSV)):
        got = {c: r[c] for c in HEAD}
        got.update(solution=int(r["solution"]), D=float(r["D"]), used=int(r["used"]), zeros=int(r["zeros"]),
                   half_period=float(r["half_period"]), A=float(r["A"]))
        values = np.array([float(r[c]) if r[c] else math.nan for c in NAMES])
        got.update(rate=values[:37], field=values[37:74], after=values[74:114], before=values[114:])
        out.append(got)
    return out


# checks

# two programs: the largest difference of F at the 37 shares, as a share of F, between two states neither of which is weak
BAR_PROGRAMS, BAR_REST, BAR_SIZE = 1e-3, 1e-3, 1e-6


def check():
    assert MUT in (None, "share", "swap", "field"), MUT
    got = load()
    if MUT == "swap":
        a, b = [r for r in got if r["program"] == "rt" and r["D"] == 4 and r["solution"] in (5, 6)]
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
    old = {}
    for r in csv.DictReader(open(os.path.join(HERE, "rest_shape.csv"))):
        old.setdefault((int(r["solution"]), float(r["D"])), []).append((float(r["share"]), float(r["rate"]), float(r["half_period"])))
    worst, where, count = 0, None, 0
    for key, points in sorted(old.items()):
        r = used.get(key)
        if not r or abs(r["half_period"] / points[0][2] - 1) > 1e-5:
            continue
        count += 1
        for x, F, _ in points:
            d = abs(float(np.interp(x + (0.025 if MUT == "share" else 0), SHARES, r["rate"])) / F - 1)
            if d > worst:
                worst, where = d, (key, x)
    verdict(count >= 10 and worst < BAR_REST, f"rest_shape.csv at {count} points, 19 shares: largest difference {worst:.1e} at {where} (bar {BAR_REST:g})")

    by = {}
    for r in got:
        by.setdefault((r["solution"], r["D"]), []).append(r)
    pairs = {}
    for key, group in sorted(by.items()):
        group.sort(key=lambda r: PROGRAMS.index(r["program"]))
        for i, a in enumerate(group):
            for b in group[i + 1:]:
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

    size = {(int(r["solution"]), float(r["D"]), r["kind"]): r for r in csv.DictReader(open(os.path.join(HERE, "center_size.csv")))
            if r["D"] != "inf"}
    diffs = [(abs(r["A"] / float(size[key]["A"]) - 1), key) for r in got
             for key in [(r["solution"], r["D"], r["program"])] if key in size and size[key]["state"] == r["state"]]
    worst, where = max(diffs)
    verdict(len(diffs) >= 200 and worst < BAR_SIZE,
            f"A against center_size.csv on {len(diffs)} states it shares: largest difference {worst:.1e} at {where} (bar {BAR_SIZE:g})")
    print("PASS" if not fails else "FAIL")
    return 1 if fails else 0


def main():
    cmd = ARGS[0] if ARGS else "check"
    return {"table": table, "check": check}[cmd]()


if __name__ == "__main__":
    sys.exit(main())
