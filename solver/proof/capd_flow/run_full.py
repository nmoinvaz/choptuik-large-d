#!/usr/bin/env python3
"""All of Theorem A(M)'s flows with capd_flow: the 6b1 covering's ray and rows, and the point certificate's path, each
stop compared with the stored enclosure as it is written. The first miss stops everything.

    python3 run_full.py forecast <cover dir> [--rate=S]
    python3 run_full.py settings                            the covering's capd_flow settings, for pilot.sh
    python3 run_full.py run <cover dir> <box.json> <box start dir> <outdir> [--procs=9] [--rate=S] [--rows=0-21]
                            [--parts=controls,cover,box] [--mutate=stored|wide]
                            [--cover=FLAGS] [--point=FLAGS] [--c1=FLAGS]
    python3 run_full.py replay <cover dir> <row or "ray"> <log> [--mutate=stored|wide]
                                                            judge a stored log's stops by the rules below; runs nothing

<cover dir>      the stored covering (ray.json, row_JJ_inputs.json)
<box.json>       the stored box run whose centre and end state are the reference
<box start dir>  box_start.py's files: point.txt, c1.txt, path.txt, chart.json, at.json
--procs          processes for the covering (the ray is one of them); the box path is one more, at the same time
--rate           CPU seconds per step for the forecast (pilot.sh prints this machine's)
--rows           a range of rows (the ray runs as far as the last one)
--cover, --point, --c1    other capd_flow settings for the covering, the centre and the C^1 run, comma separated, such
                 as --cover=num=double,order=20,tol=1e-17

Order: the controls and the ray first, then row j as soon as the ray's set at |u| = rho_j exists. The box path is run
for the centre alone, then for X' with its derivatives. Everything runs at nice 10.

Files in <outdir>: forecast.csv; rows/<job>.jsonl, one line per stop with its verdict; logs/<job>.log, capd_flow's
output; sets/, the exact sets a run resumes from; summary.json.
Resume: the same command. A job goes on from its last saved set, and a finished one is not run again. The command
refuses to start while a flow of an earlier one still runs.

Verdict of a stop, over its real components:
  miss          some component's interval is disjoint from the stored one. Both enclose the same solutions, so one of
                them is wrong: everything stops
  agree         every component overlaps, and none of capd_flow's radii is more than WIDTH = 2 times the stored one
  overlap only  every component overlaps, but a radius breaks that rule. The run goes on, and the stop does not count
                as agreement: an interval that has blown up overlaps anything
WIDTH comes from the pilots at M = 7. With these settings the largest ratio of radii is 1.012, over the first 10 stops
of row 21, all that had run when the rule was set. The same row reached 139 in 128 bits without the scales, and 2.2e3
with them in double precision, although every component overlapped. A factor 2 leaves room for the rows that had no
pilot, and is far below either failure.
On the box path the start values are far narrower than any flow, so its stops may read "overlap only"; box_test.py's
Krawczyk test at the end decides there, and it must pass.
The controls pass when their mutated run misses: the sign of [[C E] P], and the 2 of -(2 + s) Q changed to 2.000001.
--mutate=stored shifts one stored component of the first row's second disc by its own size (a miss); --mutate=wide
widens one component of capd_flow's interval there by 1e6 (overlap only).
Exit status: 0 no miss, 3 a miss (or a control that did not miss), 4 a run failed without a miss, 2 usage. replay: 0
when every stop agrees, 5 when some only overlap, 3 for a miss.
"""
import csv
import fcntl
import json
import math
import os
import signal
import subprocess
import sys
import tempfile
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import box_test as T  # noqa: E402
import flow_io as F  # noqa: E402

BIN = os.environ.get("CAPD_FLOW", os.path.join(HERE, "build", "capd_flow"))
COVER = ["--num=mp", "--prec=128", "--order=24", "--tol=1e-20"]
POINT = ["--num=mp", "--prec=160", "--order=39", "--tol=1e-34"]
C1 = ["--num=mp", "--prec=128", "--order=32", "--tol=1e-28"]
SCALES = ["--kv=0.125", "--kc=128"]
WIDTH = 2
MUTATIONS = {"sign": "sign", "eps": "eps:2.000001"}
# the pilots' mean steps in |u|, on row 21's arc and on row 0's first 3 discs, and CPU seconds per step
STEPS, RATE = ((45.54, 1.07), (528.0, 2.88)), 15.0
LOCK = None
POLL = float(os.environ.get("RUN_FULL_POLL", "5"))


def utc():
    return time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())


# ------------------------------------------------------------------------------------------------ paths
class Path:
    """phi and a list of legs: ("ray", ra, rb, tag), ("real", ra, rb, tag) or ("arc", rho, s0, [(s, tag), ...])"""

    def __init__(self, text):
        self.legs = []
        for ln in text.splitlines():
            p = ln.split()
            if not p or p[0].startswith("#"):
                continue
            if p[0] == "phi":
                self.phi = ln
            elif p[0] == "arc":
                self.legs.append(("arc", p[1], p[2], list(zip(p[3::2], p[4::2]))))
            else:
                self.legs.append(tuple(p))

    def tags(self):
        return [t for leg in self.legs for t in ([v for _, v in leg[3]] if leg[0] == "arc" else [leg[3]])]

    def after(self, tag, upto=None):
        """the text of the path from the stop `tag` (None: from the start) to the stop `upto`"""
        out, on = [self.phi], tag is None
        for leg in self.legs:
            if leg[0] != "arc":
                if on:
                    out.append(" ".join(leg))
                on = on or leg[3] == tag
                last = leg[3]
            else:
                s0, stops, last = leg[2], [], None
                for s, t in leg[3]:
                    if on:
                        stops.append(f"{s} {t}")
                        last = t
                    elif t == tag:
                        on, s0 = True, s
                    if last is not None and last == upto:
                        break
                if stops:
                    out.append(f"arc {leg[1]} {s0} " + " ".join(stops))
            if upto is not None and last == upto:
                break
        return "\n".join(out) + "\n"


# ------------------------------------------------------------------------------------------------ jobs
class Job:
    """one flow: its path, its start set, what each stop is compared with, and where it writes"""

    def __init__(self, out, name, M, mode, flags, path, start, check, expect="overlap", upto=None, save=False):
        self.name, self.M, self.mode, self.flags, self.path = name, M, mode, flags, path
        self.start, self.check, self.expect, self.upto = start, check, expect, upto
        self.out, self.rec = (os.path.join(out, d, f"{name}.{e}") for d, e in (("logs", "log"), ("rows", "jsonl")))
        self.set, self.work = (os.path.join(out, "sets", f"{name}.{e}") for e in ("set", "path"))
        self.save = os.path.join(out, "sets", name) if save else None
        self.dim = 2 * F.ncomp(M) + 1
        self.proc = self.fh = self.stop = None
        self.pos, self.seen, self.cpu, self.missed, self.failed = 0, {}, 0.0, False, None
        if os.path.exists(self.rec):
            with open(self.rec) as fh:
                for ln in fh:
                    r = json.loads(ln)
                    self.seen[r["tag"]] = r
                    self.missed = self.missed or not r["ok"]
                    self.cpu = r["cpu_total"]
        self.base = self.cpu

    def ready(self):
        return os.path.exists(self.start)

    def last(self):
        tags = self.path.tags()
        return self.upto or tags[-1]

    def done(self):
        return self.last() in self.seen

    def launch(self):
        tag = None
        if os.path.exists(self.set):
            with open(self.set) as fh:
                tag = fh.readline()[1:].strip()
        with open(self.work, "w") as fh:
            fh.write(self.path.after(tag, self.upto))
        cmd = [BIN, str(self.M), self.mode, self.set if tag else self.start, self.work, *self.flags, *SCALES,
               f"--last={self.set}"]
        cmd += [f"--save={self.save}"] if self.save else []
        self.at, self.base = tag, self.cpu
        self.fh = open(self.out, "a")
        self.fh.write(f"\n# {utc()} from {tag or 'the start set'}: {' '.join(cmd)}\n")
        self.fh.flush()
        self.pos = self.fh.tell()
        self.stop = None
        self.proc = subprocess.Popen(["nice", "-n", "10", *cmd], stdout=self.fh, stderr=self.fh,
                                     pass_fds=[LOCK.fileno()])
        print(f"{utc()} {self.name}: started from {tag or 'the start set'}, pid {self.proc.pid}", flush=True)

    def poll(self):
        """read the new complete lines; judge each stop once all of its lines are there"""
        with open(self.out) as fh:
            fh.seek(self.pos)
            text = fh.read()
        end = text.rfind("\n") + 1
        self.pos += len(text[:end].encode())
        for ln in text[:end].splitlines():
            p = ln.split()
            if not p:
                continue
            if p[0] in ("STOP", "DONE", "CPU", "FAILED:"):
                self.judge()
                if p[0] == "FAILED:":
                    self.failed = ln
                self.stop = [p[1], ln, {}, {}] if p[0] == "STOP" else None
            elif p[0] == "BOX" and self.stop:
                self.stop[2][int(p[2])] = (Fraction(p[3]), Fraction(p[4]))
            elif p[0] == "JAC" and self.stop:
                self.stop[3][int(p[2]), int(p[3])] = (Fraction(p[4]), Fraction(p[5]))
        # the last lines of a stop are its boxes (c0) or its derivatives (c1): complete ones need no next line
        want = 0 if self.mode == "c0" else self.dim * (self.M + 1)
        if self.stop and len(self.stop[2]) == self.dim and len(self.stop[3]) == want:
            self.judge()

    def judge(self):
        if not self.stop:
            return
        tag, line, box, jac = self.stop
        self.stop = None
        if len(box) != self.dim:
            return
        tag = self.at if tag == "start" else tag
        if tag is None or tag in self.seen:
            return
        w = line.split()
        cpu = float(w[w.index("cpu") + 1])
        self.cpu = self.base + cpu
        r = dict(tag=tag, utc=utc(), steps=int(w[w.index("steps") + 1]), cpu_part=cpu, cpu_total=round(self.cpu, 1))
        tallies = self.check(tag, box, jac)
        if tallies is None:
            r.update(ok=True, compared=0, verdict="not compared")
        else:
            miss, parts = sum(len(t.miss) for t in tallies), [t.record() for t in tallies]
            wide = max(p["worst_ratio"] for p in parts) > WIDTH
            r.update(ok=miss == 0 if self.expect == "overlap" else (miss > 0 or tag != self.last()),
                     verdict="miss" if miss else "overlap only" if wide else "agree",
                     compared=sum(t.n for t in tallies), missed=miss, parts=parts)
        self.seen[tag] = r
        self.missed = self.missed or not r["ok"]
        with open(self.rec, "a") as fh:
            fh.write(json.dumps(r) + "\n")
        n = r["compared"]
        part = "no stored enclosure here"
        if tallies:
            q = max(p["worst_ratio"] for p in parts)
            part = f"{n - r['missed']} of {n} overlap, radii at most {q:.4g} times the stored ones: {r['verdict']}"
        bad = "" if r["ok"] else " -- STOP" if self.expect == "overlap" else " -- THE CONTROL DID NOT MISS"
        print(f"{utc()} {self.name} {tag}: {part}{bad}; {r['cpu_total']:.0f} CPU s", flush=True)


# ------------------------------------------------------------------------------------------------ comparisons
def cover_check(d, row, mutate=(None, None)):
    """ray stops against ray.json "starts", arc stops against the disc boxes of the row's inputs; mutate: (kind, tag)"""
    M, nc, S = d["M"], F.ncomp(d["M"]), F.S

    def check(tag, box, _):
        if tag.startswith("ray"):
            ref = [(S.arb_str(a), S.arb_str(b)) for a, b in d["starts"][tag[3:]][:nc + 1]]
        else:
            dk = row["discs"][int(tag.split("_")[1])]
            ref = [(S.manexp(a), S.manexp(b)) for a, b in dk["Y0"]] + [(S.manexp(dk["w"][0]), None)]
        t = F.Tally()
        for k in range(nc):
            for part in (0, 1):
                a, b = F.scale(ref[k][part], F.unit(M, k)), box[2 * k + part]
                if tag == mutate[1] and k == part == 0:
                    if mutate[0] == "stored":
                        a = (a[0] + abs(a[0]), a[1] + abs(a[0]))
                    elif mutate[0] == "wide":
                        b = (F.S.mid(b) - 10 ** 6 * F.S.rad(b), F.S.mid(b) + 10 ** 6 * F.S.rad(b))
                t.add(T.comp_name(M, 2 * k + part), b, a)
        t.add("w", box[2 * nc], ref[nc][0])
        return [t]
    return check


def tally_stops(jobs):
    """the verdicts of all compared stops but the controls', and where the worst radius and midpoint are"""
    n, worst = dict(agree=0, overlap_only=0, miss=0), dict(worst_ratio=(0.0, None), worst_sep=(0.0, None))
    for j in jobs:
        for tag, r in j.seen.items():
            if j.expect != "overlap" or not r["compared"]:
                continue
            n[r["verdict"].replace(" ", "_")] += 1
            for p in r["parts"]:
                for k in worst:
                    if p[k] > worst[k][0]:
                        worst[k] = (p[k], f"{j.name} {tag} {p[k + '_at']}")
    line = (f"{sum(n.values())} stops: {n['agree']} agree, {n['overlap_only']} overlap only, {n['miss']} miss; largest "
            f"ratio of radii {worst['worst_ratio'][0]:.4g} ({worst['worst_ratio'][1]}), largest |mid diff| / (sum of "
            f"radii) {worst['worst_sep'][0]:.2e} ({worst['worst_sep'][1]})")
    return dict(stops=n, **{k: dict(value=v, at=at) for k, (v, at) in worst.items()}), line


def replay(cover, row, log, mutate):
    d = F.load(os.path.join(cover, "ray.json"))
    ray = row == "ray"
    inp = None if ray else F.load(os.path.join(cover, f"row_{int(row):02d}_inputs.json"))
    with tempfile.TemporaryDirectory() as tmp:
        os.mkdir(os.path.join(tmp, "rows"))
        chk = cover_check(d, inp, (mutate, "ray1" if ray else f"arc{int(row)}_1"))
        job = Job(tmp, "ray" if ray else f"row_{int(row):02d}", d["M"], "c0", [], Path("phi 3 4"), "", chk)
        job.out, job.at = log, None
        job.poll()
    n, line = tally_stops([job])
    print(line)
    n = n["stops"]
    return 3 if n["miss"] else 5 if n["overlap_only"] or not n["agree"] else 0


def box_check(M, at, end, c1):
    """the lateral solution's enclosure on the start ray; the stored run's centre state and derivatives at the end"""
    def check(tag, box, jac):
        if tag not in (at[0], end[0]):
            return None
        x, V = (at if tag == at[0] else end)[1]
        t, tv = T.tally_run(M, box, jac if c1 else {}, x, V if c1 else [])
        # over X' the state box also holds the spread of X', so only the centre run's is compared at the end
        return [t, tv] if c1 else [t]
    return check


# ------------------------------------------------------------------------------------------------ forecast
def forecast(d, rate, rows):
    rho = d["rho"]

    def step(u):
        (a, p), (b, q) = STEPS
        return p + (q - p) * (math.sqrt(u) - math.sqrt(a)) / (math.sqrt(b) - math.sqrt(a))
    t, out = 0.0, []
    for j, u in enumerate(rho):
        if j:
            n = (rho[j - 1] - u) / step(u)
            h = n * rate / 3600
            out.append(dict(job=f"ray leg {j}", u=u, length=round(rho[j - 1] - u, 1), steps=round(n), cpu_h=h,
                            starts_h=t))
            t += h
    for j in rows:
        n = 0.75 * math.pi * rho[j] / step(rho[j])
        out.append(dict(job=f"row_{j:02d}", u=rho[j], length=round(0.75 * math.pi * rho[j], 1), steps=round(n),
                        cpu_h=n * rate / 3600, starts_h=sum(r["cpu_h"] for r in out[:j])))
    return out


def show(fc, procs):
    print("| job | \\|u\\| | arc length | steps | CPU h | set ready after h |\n|---|---|---|---|---|---|")
    for r in fc:
        if r["job"].startswith("row"):
            print(f"| {r['job']} | {r['u']} | {r['length']} | {r['steps']} | {r['cpu_h']:.2f} | {r['starts_h']:.2f} |")
    ray = [r for r in fc if r["job"].startswith("ray")]
    print(f"| ray, {len(ray)} legs | to {ray[-1]['u']} | {sum(r['length'] for r in ray):.0f} | "
          f"{sum(r['steps'] for r in ray)} | {sum(r['cpu_h'] for r in ray):.2f} | 0 |")
    # list scheduling: the ray holds one process, then each row in turn takes the first free one
    free = [0.0] * (procs - 1) + [sum(r["cpu_h"] for r in ray)]
    for r in (r for r in fc if r["job"].startswith("row")):
        i = min(range(procs), key=lambda k: max(free[k], r["starts_h"]))
        free[i] = max(free[i], r["starts_h"]) + r["cpu_h"]
    print(f"\ntotal {sum(r['cpu_h'] for r in fc):.1f} CPU h; {max(free):.1f} h on {procs} processes, if each has a "
          "core to itself")


# ------------------------------------------------------------------------------------------------ the run
def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = {k: v for k, _, v in (a[2:].partition("=") for a in sys.argv[1:] if a.startswith("--"))}
    if args == ["settings"]:
        print(" ".join(COVER + SCALES))
        return 0
    if len(args) == 4 and args[0] == "replay":
        return replay(*args[1:], opt.get("mutate"))
    if not args or args[0] not in ("run", "forecast") or len(args) != (5 if args[0] == "run" else 2):
        print(__doc__)
        return 2
    d = F.load(os.path.join(args[1], "ray.json"))
    M, rate, procs = d["M"], float(opt.get("rate", RATE)), int(opt.get("procs", "9"))
    a, _, b = opt.get("rows", f"0-{len(d['rho']) - 1}").partition("-")
    rows = list(range(int(a), int(b or a) + 1))
    fc = forecast(d, rate, rows)
    show(fc, procs)
    if args[0] == "forecast":
        return 0
    boxfile, bdir, out = args[2:]
    for sub in ("rows", "logs", "sets"):
        os.makedirs(os.path.join(out, sub), exist_ok=True)
    with open(os.path.join(out, "forecast.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(fc[0]))
        wr.writeheader()
        wr.writerows(fc)
    global LOCK
    LOCK = open(os.path.join(out, "lock"), "w")         # each flow inherits it
    try:
        fcntl.flock(LOCK, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        print(f"{out}: a flow of an earlier command still runs")
        return 2
    parts = opt.get("parts", "controls,cover,box").split(",")
    flags, fpoint, fc1 = ([f"--{f}" for f in opt[k].split(",")] if k in opt else v
                          for k, v in (("cover", COVER), ("point", POINT), ("c1", C1)))

    def put(name, fn):
        p = os.path.join(out, "sets", name)
        if not os.path.exists(p):
            fn(p)
        return p

    def text(fn, *a):
        tmp = os.path.join(out, "sets", "tmp.path")
        fn(*a[:-1], tmp, a[-1])
        with open(tmp) as fh:
            return fh.read()
    cover, box = [], []
    ray = os.path.join(args[1], "ray.json")
    inputs = {j: os.path.join(args[1], f"row_{j:02d}_inputs.json") for j in rows}
    if "controls" in parts and "cover" in parts:
        j = len(d["rho"]) - 1
        s = put(f"start_{j}.txt", lambda p: F.start6b1(ray, p, {"set": str(j)}))
        inp = os.path.join(args[1], f"row_{j:02d}_inputs.json")
        pth, chk = Path(text(F.path6b1, ray, inp, {"from": str(j)})), cover_check(d, F.load(inp))
        cover += [Job(out, f"control_row{j}_{k}", M, "c0", flags + [f"--mutate={v}"], pth, s, chk, "miss", f"arc{j}_1")
                  for k, v in MUTATIONS.items()]
    if "cover" in parts:
        s = put("start_0.txt", lambda p: F.start6b1(ray, p, {}))
        if rows[-1] > 0:
            pth = Path(text(F.path6b1, ray, "-", {"rayonly": str(rows[-1])}))
            cover.append(Job(out, "ray", M, "c0", flags, pth, s, cover_check(d, None), save=True))
        for j in rows:
            start = s if j == 0 else os.path.join(out, "sets", f"ray_ray{j}.set")
            mut = (opt.get("mutate"), f"arc{j}_1" if j == rows[0] else None)
            pth = Path(text(F.path6b1, ray, inputs[j], {"from": str(j)}))
            cover.append(Job(out, f"row_{j:02d}", M, "c0", flags, pth, start, cover_check(d, F.load(inputs[j]), mut)))
    if "box" in parts:
        if T.inside(os.path.join(bdir, "chart.json"), boxfile):
            print("the box X' is not inside the stored certificate's X: nothing started")
            return 2
        with open(os.path.join(bdir, "path.txt")) as fh:
            pth = Path(fh.read())
        at = F.load(os.path.join(bdir, "at.json"))
        at = [[T.iv(v) for v in at["x"]], [[T.iv(v) for v in c] for c in at["V"]]]
        _, x, V = T.stored_end(boxfile)
        first, last = pth.tags()[0], pth.tags()[-1]
        chk = [box_check(M, (first, at), (last, (x, V)), c1) for c1 in (False, True)]
        c1, pt = (os.path.join(bdir, f) for f in ("c1.txt", "point.txt"))
        if "controls" in parts:
            box += [Job(out, f"control_box_{k}", M, "c1", fc1 + [f"--mutate={v}"], pth, c1, chk[1], "miss", first)
                    for k, v in MUTATIONS.items()]
        box += [Job(out, "box_point", M, "c0", fpoint, pth, pt, chk[0]),
                Job(out, "box_c1", M, "c1", fc1, pth, c1, chk[1])]
    jobs = cover + box
    with open(os.path.join(out, "run.log"), "a") as fh:
        fh.write(f"{utc()} {' '.join(sys.argv)}\n")

    def halt(*_):
        for j in jobs:
            if j.proc and j.proc.poll() is None:
                j.proc.terminate()
                j.proc.wait()
    signal.signal(signal.SIGTERM, lambda *_: (halt(), sys.exit(1)))
    try:
        while True:
            for pool, slots in ((cover, procs), (box, 1)):
                live = [j for j in pool if j.proc]
                for j in live:
                    code = j.proc.poll()
                    j.poll()
                    if code is not None:
                        j.proc = None
                        j.fh.close()
                        if not j.done():
                            j.failed = j.failed or f"exit {code}"
                            print(f"{utc()} {j.name}: FAILED, {j.failed}", flush=True)
                if any(j.missed for j in pool):
                    break
                live = [j for j in pool if j.proc]
                wait = [j for j in pool if not j.proc and not j.done() and not j.failed and j.ready()]
                for j in wait[:max(0, slots - len(live))]:
                    j.launch()
            miss = [j.name for j in jobs if j.missed]
            if miss or not any(j.proc for j in jobs):
                break
            time.sleep(POLL)
    finally:
        halt()
    left = [j.name for j in jobs if not j.done()]
    rc = 3 if miss else 4 if left else 0
    if rc == 0 and "box" in parts:
        rc = T.zero(os.path.join(out, "logs", "box_point.log"), os.path.join(out, "logs", "box_c1.log"), last,
                    os.path.join(bdir, "chart.json"))
    n, line = tally_stops(jobs)
    with open(os.path.join(out, "summary.json"), "w") as fh:
        rec = dict(utc=utc(), miss=miss, unfinished=left, exit=rc, **n, cpu_h={j.name: j.cpu / 3600 for j in jobs})
        json.dump(rec, fh, indent=1)
    print(line)
    n = n["stops"]
    end = (f"MISS in {', '.join(miss)}: everything stopped" if miss else
           f"UNFINISHED: {', '.join(left)}" if left else "ALL FLOWS: " + ("PASS" if rc == 0 else "FAIL"))
    print(f"{utc()} {end} ({n['agree']} stops agree, {n['overlap_only']} overlap only, {n['miss']} miss)")
    return rc


if __name__ == "__main__":
    sys.exit(main())
