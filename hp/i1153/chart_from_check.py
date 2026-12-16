#!/usr/bin/env python3
"""#1153: march_rn.py --build --at_z1 and --chart_from do what they say, on planted states with the kernel stubbed.

    python3 -I chart_from_check.py [--mutate=ignore_c|shift]

Runs march_rn.build on small planted states (M 8, four nodes, the valley [0.005, 0.02]) with pilot.Chart, renode.columns,
renode.Profile and the series_at call replaced by stubs: a chart's model and kernel margin is 6e-4 times the overlap of its h
with the planted new chart's (so Z1's old chart has 3e-4 and fails B1, -h and h = 0 fail B1, C's h passes), and the kernel's
|F| is 3e-4. No kernel is called. Cases and verdicts, written before the first run:
  1. --at_z1 --keep_chart --chart_from C: exit 0; the written state's unknowns and Delta are Z1's bit for bit, its D is
     Z1's, its h, h' and plan are C's bit for bit; the log has B1, B2 and KEEP pass lines; the record has at_z1 and chart_from.
  2. the same with --mutate keep: exit 1 with a KEEP: FAIL line, no npz.
  3. the same with --mutate sign and --mutate zero: exit 1 with a B1: FAIL line, no npz.
  4. --at_z1 --keep_chart without --chart_from (Z1's own old chart): exit 1 at B1.
  5. --at_z1 alone (a design at Z1): exit 0; the unknowns are Z1's, h is the design's.
  6. refusals (SystemExit): --at_z1 at another D; --at_z1 with Z2 given; --chart_from without --keep_chart; C of other nodes.
  7. the walk's build (Z1, Z2, Z3, --z4, --keep_chart, no new flag): exit 1 at B1 as before (Z1's chart has 3e-4), so the
     old path still reads Z1's chart; and with Z1's h made C's, exit 0 with KEEP against Z1.
--mutate=ignore_c reads C as Z1 (the flag ignored), and case 1 must fail; --mutate=shift moves the at_z1 start's Delta by one
ulp, and cases 1 and 5 must fail. Exit 0 when every case gives its verdict.
"""
import io
import json
import os
import subprocess
import sys
import tempfile
from contextlib import redirect_stdout

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import numpy as np  # noqa: E402

import march_rn  # noqa: E402
import pilot  # noqa: E402
import renode  # noqa: E402
from hpkernel.driver import load, save  # noqa: E402

M, NODES, VALLEY = 8, [0.0025, 0.005, 0.02, 0.5], [0.005, 0.02]
TH = np.pi * np.arange(M) / M
H_NEW = 1e-3 * np.cos(2 * TH)
HP_NEW = -2e-3 * np.sin(2 * TH)
H_OLD = 0.5 * H_NEW + 1e-4 * np.cos(4 * TH)  # overlap 0.5 with the new chart: model margin 3e-4
HP_OLD = 0.5 * HP_NEW - 4e-4 * np.sin(4 * TH)


def overlap(h):
    return float(np.dot(h, H_NEW) / np.dot(H_NEW, H_NEW))


def state(D, h, hp, valley_steps, seed, nodes=NODES):
    rng = np.random.default_rng(seed)
    n = 4 * (len(nodes) + 1) * M + 1
    zh = rng.standard_normal(n)
    zl = rng.standard_normal(n) * 1e-17
    zh[-1], zl[-1] = 2.05 + 1e-3 * seed, 1e-17 * seed
    segs = [list(np.linspace(nodes[i], nodes[i + 1], 3 if (nodes[i], nodes[i + 1]) != tuple(VALLEY) else valley_steps + 1))
            for i in range(len(nodes) - 1)]
    meta = dict(D=D, M=M, nodes=list(nodes), segs=[[float(x) for x in g] for g in segs], valley=VALLEY, h=list(map(float, h)),
                hp=list(map(float, hp)), kt=36, kc=60, ks=100, kfreeze=None, match_node=None, design=dict(eps0=5e-4),
                start="fp", state="x.npz")
    return zh, zl, meta


class Chart:
    """pilot.Chart's interface on planted data: the margin is 6e-4 times h's overlap with the new chart"""

    def __init__(self, zh, zl, meta, threads, A, kappa, mutate, tol_step, hmax, segs_t=None, iv=None, log=print):
        self.M, self.nodes = int(meta["M"]), list(meta["nodes"])
        self.b = next(i for i in range(len(self.nodes) - 1) if [self.nodes[i], self.nodes[i + 1]] == list(meta["valley"]))
        self.xa, self.xb = self.nodes[self.b], self.nodes[self.b + 1]
        self.h, self.hp = np.array(meta["h"], float), np.array(meta["hp"], float)
        if segs_t is None:  # the kernel's plan on this chart: a fresh step count, the other segments kept
            segs_t = [list(g) for g in meta["segs"]]
            segs_t[self.b] = [float(x) for x in np.linspace(self.xa, self.xb, 7)]
            log(f"plan on the true chart: stub, {len(segs_t[self.b]) - 1} steps")
        self.segs = [list(g) for g in segs_t]

    def F(self, zh, zl):
        return 3e-4

    def profile(self, zh, zl, mutate=""):
        return dict(steps=len(self.segs[self.b]) - 1, finite=True, margin_min=6e-4 * overlap(self.h), gap_min=-2.5e-3,
                    mean_min=0.019, end_rel=1e-5)


class Profile:
    def __init__(self, xi, X, C, xa, xb, omega):
        pass

    def evaluate(self, h, hp):
        return dict(margin=6e-4 * overlap(np.asarray(h)), margin_xi=0.0093, margin_theta_index=0, gap=-2.5e-3, m_margin=1e-2,
                    min_xxi=0.7, h_max=float(np.abs(h).max()), omega_hp_peak=1e-2)

    def designed(self, eps0, kmax=80, steps=12):
        return H_NEW.copy(), HP_NEW.copy(), 0.0, self.evaluate(H_NEW, HP_NEW)


def fake_series(cmd, capture_output=True, text=True):
    return subprocess.CompletedProcess(cmd, 0, stdout=f"D {cmd[-1]} x x x 2.0509 x\n", stderr="")


def run(argv):
    """march_rn.main on argv: (exit code or the SystemExit text, the printed log)"""
    old = sys.argv
    sys.argv = ["march_rn.py"] + argv
    out = io.StringIO()
    try:
        with redirect_stdout(out):
            rc = march_rn.main()
    except SystemExit as e:
        rc = e.code if isinstance(e.code, int) else f"refused: {e.code}"
    finally:
        sys.argv = old
    return rc, out.getvalue()


def main():
    mutate = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
    pilot.Chart = Chart
    renode.Profile = Profile
    renode.columns = lambda ch, zh, zl, bs: (np.zeros(3), np.zeros((3, M)), np.zeros((3, M)))
    march_rn.subprocess.run = fake_series
    w = tempfile.mkdtemp(prefix="chart_from_check_")
    p = lambda name: os.path.join(w, name)  # noqa: E731
    z1 = state(3.00909375, H_OLD, HP_OLD, 9, 1)
    save(p("z1.npz"), *z1)
    save(p("z2.npz"), *state(3.009125, H_OLD, HP_OLD, 9, 2))
    save(p("z3.npz"), *state(3.00915625, H_OLD, HP_OLD, 9, 3))
    save(p("z4.npz"), *state(3.0091875, H_OLD, HP_OLD, 9, 4))
    c = state(3.00909375, H_NEW, HP_NEW, 5, 5)
    save(p("c.npz"), *c)
    save(p("c_nodes.npz"), *state(3.00909375, H_NEW, HP_NEW, 5, 6, nodes=[0.0025, 0.005, 0.02, 0.4, 0.5]))
    z1n = state(3.00909375, H_NEW, HP_NEW, 5, 1)  # case 7b: Z1 on the new chart
    save(p("z1n.npz"), *z1n)
    if mutate == "ignore_c":
        real_load = march_rn.load
        march_rn.load = lambda path: real_load(p("z1.npz") if path == p("c.npz") else path)
    if mutate == "shift":
        real_start = pilot.start_state

        def shifted(zh, zl, meta, *rest):
            zh, zl, meta, segs, iv = real_start(zh, zl, meta, *rest)
            if not rest:
                zh[-1] = np.nextafter(zh[-1], np.inf)
            return zh, zl, meta, segs, iv
        pilot.start_state = shifted
    common = ["--threads", "1", "--allow_unraw", "--refs", w]
    D1 = "3.00909375"
    ok = True

    def verdict(name, good, detail=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{'ok  ' if good else 'FAIL'} {name}{': ' + detail if detail else ''}")

    def written(out, tag):
        f = p(f"{out}/{tag}s_D{march_rn.lowD_dd.dname(float(D1))}_M{M}.npz")
        return load(f) if os.path.exists(f) else None

    # 1. the renewal's re-chart
    rc, log = run(["--build", p("o1"), p("z1.npz"), "-", "-", D1, "--at_z1", "--keep_chart", "--chart_from", p("c.npz"),
                   "--tag", "t"] + common)
    s = written("o1", "t")
    good = rc == 0 and s is not None
    if good:
        zh, zl, meta = s
        rec = json.load(open(p(f"o1/ts_D{march_rn.lowD_dd.dname(float(D1))}_M{M}.json")))
        good = (np.array_equal(zh, z1[0]) and np.array_equal(zl, z1[1]) and meta["D"] == z1[2]["D"]
                and meta["h"] == c[2]["h"] and meta["hp"] == c[2]["hp"] and meta["segs"] == c[2]["segs"]
                and all(f"{k}: pass" in log for k in ("B1", "B2", "KEEP")) and rec["at_z1"] is True
                and rec["chart_from"] == "c.npz"
                and rec["Delta0"] == str(march_rn.Decimal(z1[0][-1]) + march_rn.Decimal(z1[1][-1])))
    verdict("1. --at_z1 --keep_chart --chart_from C: Z1's unknowns and D, C's h, h' and plan, B1 B2 KEEP pass", good, f"rc {rc}")
    # 2. the KEEP control
    rc, log = run(["--build", p("o2"), p("z1.npz"), "-", "-", D1, "--at_z1", "--keep_chart", "--chart_from", p("c.npz"),
                   "--tag", "t", "--mutate", "keep"] + common)
    verdict("2. --mutate keep: exit 1 at KEEP, no npz", rc == 1 and "KEEP: FAIL" in log and "B1: pass" in log
            and not os.path.exists(p(f"o2/ts_keep_D{march_rn.lowD_dd.dname(float(D1))}_M{M}.npz")), f"rc {rc}")
    # 3. the B1 controls on C's chart
    for mu in ("sign", "zero"):
        rc, log = run(["--build", p("o3"), p("z1.npz"), "-", "-", D1, "--at_z1", "--keep_chart", "--chart_from", p("c.npz"),
                       "--tag", "t", "--mutate", mu] + common)
        verdict(f"3. --mutate {mu}: exit 1 at B1", rc == 1 and "B1: FAIL" in log and "KEEP" not in log, f"rc {rc}")
    # 4. Z1's own (old) chart at Z1
    rc, log = run(["--build", p("o4"), p("z1.npz"), "-", "-", D1, "--at_z1", "--keep_chart", "--tag", "t"] + common)
    verdict("4. --at_z1 --keep_chart, no --chart_from: Z1's old chart fails B1", rc == 1 and "B1: FAIL" in log, f"rc {rc}")
    # 5. a design at Z1
    rc, log = run(["--build", p("o5"), p("z1.npz"), "-", "-", D1, "--at_z1", "--tag", "t"] + common)
    s = written("o5", "t")
    good = (rc == 0 and s is not None and np.array_equal(s[0], z1[0]) and np.array_equal(s[1], z1[1])
            and s[2]["h"] == list(map(float, H_NEW)) and "(plan predicted state)" in log)
    verdict("5. --at_z1 design: Z1's unknowns, the designed h, a fresh plan", good, f"rc {rc}")
    # 6. refusals
    for name, argv in (("--at_z1 at another D", [p("z1.npz"), "-", "-", "3.009125", "--at_z1"]),
                       ("--at_z1 with Z2 given", [p("z1.npz"), p("z2.npz"), "-", D1, "--at_z1"]),
                       ("--chart_from without --keep_chart", [p("z1.npz"), "-", "-", D1, "--at_z1", "--chart_from", p("c.npz")]),
                       ("C of other nodes", [p("z1.npz"), "-", "-", D1, "--at_z1", "--keep_chart", "--chart_from",
                                             p("c_nodes.npz")])):
        rc, _ = run(["--build", p("o6")] + argv + ["--tag", "t"] + common)
        verdict(f"6. refused: {name}", isinstance(rc, str) and rc.startswith("refused"), str(rc)[:110])
    # 7. the walk's build is unchanged: Z1's chart is kept and tested
    walk = [p("z2.npz"), p("z3.npz"), "3.00903125", "--keep_chart", "--delta0", "quad", "--z4", p("z4.npz"), "--tag", "t"]
    rc, log = run(["--build", p("o7"), p("z1.npz")] + walk + common)
    verdict("7a. the walk's build on Z1's old chart: exit 1 at B1", rc == 1 and "B1: FAIL" in log, f"rc {rc}")
    rc, log = run(["--build", p("o7b"), p("z1n.npz")] + walk + common)
    verdict("7b. the walk's build with Z1 on the new chart: exit 0, KEEP against Z1", rc == 0 and "KEEP: pass" in log
            and "Z1's stored ones" in log, f"rc {rc}")
    print(f"temp dir {w} (not removed)")
    print("chart_from_check", "passed" if ok else "FAILED", f"(mutate {mutate or 'none'})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
